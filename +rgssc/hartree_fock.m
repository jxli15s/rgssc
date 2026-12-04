function res = hartree_fock(opts)
%HARTREE_FOCK  Self-consistent Hartree-Fock for charge-neutral N-layer rhombohedral graphene.
%
%   res = rgssc.hartree_fock(Name=Value, ...)
%
%   Solves the Hartree-Fock problem of the two-band model (rgssc.two_band_hamiltonian
%   + U_ext * rgssc.interlayer_potential) for the four spin-valley flavours with the
%   dual-gate-screened Coulomb interaction (rgssc.coulomb_dual_gate). The
%   8 x 8 basis is spin (up, down) x valley (K, K') x sublattice (A_1, B_N):
%       index = 4*s + 2*v + o + 1,   s, v, o in {0, 1}.
%
%   Self-energy at every iteration:
%     Fock      : -(1/A) sum_k' V(k-k') rho(k')  (FFT convolution on the mesh)
%     Hartree   : q -> 0 limit, diagonal in sublattice, from the total layer densities
%     Valley interchange (VI): -alpha_VI * C_VI * (1/A) * (k-summed rho), exchanged
%                between valleys within the same spin (alpha_VI = 0 switches it off)
%   The density is mixed linearly (rho_in = mix*rho_new + (1-mix)*rho_old) and the
%   Fock+Hartree+VI self-energy is C3-symmetrized on the mesh (fix_c3 = true).
%
%   Name-value options (defaults are the values used in the paper, except nk and
%   kmax: the paper used nk = 501, kmax = 0.150 for Fig. 3 and a 2001 x 2001 mesh
%   for the U_ext scan of Fig. 2)
%     U_ext      (0)       interlayer potential between the outermost layers (meV)
%     Seed       ("LAF")   initial order: "LAF", "QVH", "QAH" or "none"
%     SeedMass   (5)       amplitude of the seed mass (meV)
%     N          (5)       number of layers
%     nk         (201)     mesh points per direction (odd)
%     kmax       (0.150)   mesh half-width in units of 1/a
%     epsilon    (27)      effective dielectric constant
%     d_gate_cm  (36.9e-7) distance from the mid-plane to each gate (cm)
%     alpha_VI   (0.03)    strength of the valley-interchange term
%     beta       (58)      inverse temperature (1/meV)
%     mix        (0.30)    linear mixing parameter
%     tol        (3e-8)    convergence threshold on the density change
%     max_iter   (500)     maximum number of iterations
%     ne         (0)       carrier density (cm^-2), 0 = charge neutrality
%     fix_c3     (true)    C3-symmetrize the self-energy
%     SecondOrderGamma3 (false)  include the second-order gamma3 terms of Methods
%                          Eq. (6) in H0 and HU (N = 5 only); the paper's
%                          results were computed without them (false)
%     verbose    (true)    print the iteration history
%
%   Output struct res:
%     mesh            k mesh (rgssc.kmesh_c3); kx, ky in units of 1/a
%     H0, HU          nk x nk x 8 x 8 bare Hamiltonian and displacement-field term (meV)
%     H               converged HF Hamiltonian H0 + U_ext*HU + Sigma (meV)
%     Sigma           HF self-energy (meV)
%     E, V            eigenvalues (nk x nk x 8, ascending) and eigenvectors of H
%     rho             density matrix rho(k)_{ij} = <c_j^dag c_i>
%     mu              chemical potential (meV)
%     converged, n_iter, err, history
%     Etot, E0        sum_k Tr[(H + H_n) rho]/2 and sum_k Tr[H_n rho], H_n = H0 + U_ext*HU
%     order           k-averaged order parameters (O_LAF = <S_z L_z>, O_QVH = <L_z>, ...)
%     gap             global gap summary (meV)
%     params          all parameters used

    arguments
        opts.U_ext (1,1) double = 0
        opts.Seed (1,1) string = "LAF"
        opts.SeedMass (1,1) double = 5
        opts.N (1,1) double = 5
        opts.nk (1,1) double = 201
        opts.kmax (1,1) double = 0.150
        opts.epsilon (1,1) double = 27
        opts.d_gate_cm (1,1) double = 36.9e-7
        opts.d_layer_cm (1,1) double = 3.35e-8
        opts.a_lat_cm (1,1) double = 2.46e-8
        opts.ke (1,1) double = 1.44e-4
        opts.alpha_VI (1,1) double = 0.03
        opts.beta (1,1) double = 58
        opts.mix (1,1) double = 0.30
        opts.tol (1,1) double = 3e-8
        opts.max_iter (1,1) double = 500
        opts.ne (1,1) double = 0
        opts.fix_c3 (1,1) logical = true
        opts.SecondOrderGamma3 (1,1) logical = false
        opts.verbose (1,1) logical = true
    end

    N = opts.N;
    mesh = rgssc.kmesh_c3(opts.nk, opts.kmax, opts.a_lat_cm);
    nk = mesh.nk;
    A = mesh.A;
    swm = rgssc.swm_parameters(N);
    ops = flavour_operators();
    C3op = c3_operator(ops, N);
    C = rgssc.coulomb_dual_gate(mesh, N, opts.epsilon, opts.d_gate_cm, opts.d_layer_cm, opts.ke);

    if opts.verbose
        fprintf('[rgssc.hartree_fock] N=%d nk=%d kmax=%.4g (1/a) eps=%.4g d_gate=%.4g nm alpha_VI=%.4g U_ext=%.4g meV seed=%s 2nd-order gamma3=%d\n', ...
            N, nk, opts.kmax, opts.epsilon, opts.d_gate_cm*1e7, opts.alpha_VI, opts.U_ext, opts.Seed, opts.SecondOrderGamma3);
    end

    % ---- one-body Hamiltonian ----
    H0 = build_H0(mesh, swm, opts.SecondOrderGamma3);
    HU = build_HU(mesh, swm, opts.SecondOrderGamma3);
    Hn = H0 + opts.U_ext * HU;

    % ---- seed density from H_n + seed potential ----
    seedV = seed_matrix(opts.Seed, opts.SeedMass, ops);
    [E, V] = diag_batch(Hn + reshape(seedV, 1, 1, 8, 8));
    mu = solve_mu(E, opts.ne, A, opts.beta);
    rho_seed = rho_from_eig(V, fermi_dirac_safe(E, mu, opts.beta));

    % ---- SCF loop ----
    rho_old = rho_seed;
    rho_new = rho_seed;
    history = struct('err', [], 'mu', [], 'Etot', []);
    err = Inf; Etot = NaN; E0 = NaN; Sigma = []; H = [];
    n_iter = 0;
    for it = 1:opts.max_iter
        rho_mix = opts.mix * rho_new + (1 - opts.mix) * rho_old;

        Sigma = hf_self_energy(rho_mix, C, A, opts.alpha_VI);
        if opts.fix_c3
            Sigma = c3_symmetrize(nk, mesh.c3_x, mesh.c3_y, Sigma, C3op);
        end

        H = Hn + Sigma;
        [E, V] = diag_batch(H);
        mu = solve_mu(E, opts.ne, A, opts.beta);

        rho_old = rho_new;
        rho_new = rho_from_eig(V, fermi_dirac_safe(E, mu, opts.beta));

        [Etot, E0] = total_energies(H, Hn, rho_new);
        err = density_error(rho_new, rho_old);
        n_iter = it;
        history.err(it) = err;
        history.mu(it) = mu;
        history.Etot(it) = Etot;

        if opts.verbose
            fprintf('  iter %3d: err=%.3e  mu=%.9f meV  Etot=%.10e meV\n', it, err, mu, Etot);
        end
        if err < opts.tol
            break;
        end
    end

    % ---- outputs ----
    res = struct();
    res.mesh = mesh;
    res.H0 = H0;
    res.HU = HU;
    res.H = H;
    res.Sigma = Sigma;
    res.E = E;
    res.V = V;
    res.rho = rho_new;
    res.mu = mu;
    res.converged = err < opts.tol;
    res.n_iter = n_iter;
    res.err = err;
    res.history = history;
    res.Etot = Etot;
    res.E0 = E0;
    res.order = order_summary(rho_new, ops);
    res.gap = gap_summary(E, mu);
    res.params = opts;
    res.params.swm = swm;
    res.params.basis = "spin(up,dn) x valley(K,K') x sublattice(A_1,B_N); energies in meV";

    if opts.verbose
        fprintf('[rgssc.hartree_fock] converged=%d after %d iterations; O_LAF=%.4e O_QVH=%.4e; global gap=%.4f meV\n', ...
            res.converged, n_iter, res.order.O_LAF, res.order.O_QVH, res.gap.global_gap_meV);
    end
end

%% ========================================================================
%% local functions
%% ========================================================================

function ops = flavour_operators()
% 8 x 8 operators, basis spin x valley x sublattice
    s0 = eye(2); sx = [0 1; 1 0]; sz = [1 0; 0 -1];
    ops.eye8 = kron(s0, kron(s0, s0));
    ops.Sx = kron(sx, kron(s0, s0));
    ops.Sz = kron(sz, kron(s0, s0));
    ops.Vx = kron(s0, kron(sx, s0));
    ops.Vz = kron(s0, kron(sz, s0));
    ops.Lx = kron(s0, kron(s0, sx));
    ops.Lz = kron(s0, kron(s0, sz));
end

function C3op = c3_operator(ops, N)
% Unitary representation of C3 on the 8 x 8 basis, matched to rgssc.kmesh_c3
% (which maps k -> R(+120 deg) k).
    C3op = 0.5 * (ops.eye8 + ops.Lz) + ...
        0.5 * (ops.eye8 - ops.Lz) * (-0.5 * ops.eye8 + sqrt(3)/2 * 1i * ops.Vz);
    if N == 5
        % In valley tau the N = 5 off-diagonal elements (conj(Pi)^5, conj(Pi)^2)
        % acquire exp(+i tau 2 pi/3) under the mesh rotation.
        C3op = C3op';
    end
end

function H0 = build_H0(mesh, swm, so2)
    nk = mesh.nk;
    hK = rgssc.two_band_hamiltonian(mesh.kx, mesh.ky, +1, swm, SecondOrderGamma3=so2);
    hKp = rgssc.two_band_hamiltonian(mesh.kx, mesh.ky, -1, swm, SecondOrderGamma3=so2);
    H0 = complex(zeros(nk, nk, 8, 8));
    for s = 0:1
        iK = 4*s + (1:2);
        iKp = 4*s + (3:4);
        H0(:,:,iK,iK) = hK;
        H0(:,:,iKp,iKp) = hKp;
    end
end

function HU = build_HU(mesh, swm, so2)
% flavour f = 2s + v (s = spin, v = 0 for K and 1 for K'); g is valley
% dependent only through the second-order gamma3 term
    nk = mesh.nk;
    g = {rgssc.interlayer_potential(mesh.kx, mesh.ky, swm, Tau=+1, SecondOrderGamma3=so2), ...
         rgssc.interlayer_potential(mesh.kx, mesh.ky, swm, Tau=-1, SecondOrderGamma3=so2)};
    HU = zeros(nk, nk, 8, 8);
    for f = 0:3
        v = mod(f, 2);
        HU(:,:,2*f+1,2*f+1) = g{v+1};
        HU(:,:,2*f+2,2*f+2) = -g{v+1};
    end
end

function seedV = seed_matrix(seed, m, ops)
    switch lower(strtrim(seed))
        case {"laf", "lafz"}
            K_up = m; Kp_up = m; K_dn = -m; Kp_dn = -m;
        case {"qvh", "qvhz"}
            K_up = m; Kp_up = m; K_dn = m; Kp_dn = m;
        case {"qah", "qahz"}
            K_up = -m; Kp_up = m; K_dn = m; Kp_dn = m;
        case {"none", "zero"}
            K_up = 0; Kp_up = 0; K_dn = 0; Kp_dn = 0;
        otherwise
            error('rgssc:hartree_fock:seed', 'Unknown seed "%s".', seed);
    end
    seedV = ...
        K_up  * (ops.eye8 + ops.Vz) * (ops.eye8 + ops.Sz) * ops.Lz / 4 + ...
        K_dn  * (ops.eye8 + ops.Vz) * (ops.eye8 - ops.Sz) * ops.Lz / 4 + ...
        Kp_up * (ops.eye8 - ops.Vz) * (ops.eye8 + ops.Sz) * ops.Lz / 4 + ...
        Kp_dn * (ops.eye8 - ops.Vz) * (ops.eye8 - ops.Sz) * ops.Lz / 4;
    seedV = (seedV + seedV') / 2;
end

function Sigma = hf_self_energy(rho_k, C, A, alpha_VI)
% Fock (FFT convolution) + valley interchange + Hartree (q -> 0)
    Nb = size(rho_k, 3);

    rho_r = fft2(rho_k);
    VFr = -rho_r .* C.V_r / A;
    Sigma = ifftshift(ifftshift(ifft2(VFr), 1), 2);

    rho_sum = squeeze(sum(sum(rho_k, 1), 2));   % Nb x Nb

    % valley interchange: exchange between the two valleys of the same spin
    V_VI = complex(zeros(Nb, Nb));
    if abs(alpha_VI) > 0
        tV = -alpha_VI * C.C_VI * rho_sum / A;
        tV = tV .* kron(ones(4,4), eye(2));
        rows1 = [1:2, 5:6];      % valley K  (spin up, spin down)
        rows2 = [3:4, 7:8];      % valley K'
        V_VI(rows1,rows1) = tV(rows2,rows2);
        V_VI(rows2,rows2) = tV(rows1,rows1);
    end

    % Hartree: layer densities, same-layer (V_s0) and other-layer (V_d0) couplings
    diag_D = zeros(Nb, 1);
    diag_D(1:2:end) = real(trace(rho_sum(2:2:end,2:2:end)));   % density on B_N
    diag_D(2:2:end) = real(trace(rho_sum(1:2:end,1:2:end)));   % density on A_1
    diag_S = zeros(Nb, 1);
    diag_S(2:2:end) = diag_D(1:2:end);
    diag_S(1:2:end) = diag_D(2:2:end);
    V_H = (C.V_d0*diag(diag_D) + C.V_s0*diag(diag_S)) / A;

    Sigma = Sigma + reshape(V_VI + V_H, 1, 1, Nb, Nb);
end

function Sigma = c3_symmetrize(nk, c3_x, c3_y, Sigma, C3op)
% Sigma(k) -> [Sigma(k) + C^dag Sigma(Rk) C + C Sigma(R^2 k) C^dag]/3 on the mesh
    V0 = Sigma;
    Nb = size(V0, 3);
    valid = c3_x >= 1 & c3_x <= nk & c3_y >= 1 & c3_y <= nk;
    idx0 = find(valid);
    if isempty(idx0)
        return
    end
    idx1 = sub2ind([nk,nk], c3_y(idx0), c3_x(idx0));
    idx2 = sub2ind([nk,nk], c3_y(idx1), c3_x(idx1));

    Vflat = reshape(V0, nk*nk, Nb, Nb);
    P0 = permute(Vflat(idx0,:,:), [2 3 1]);
    P1 = permute(Vflat(idx1,:,:), [2 3 1]);
    P2 = permute(Vflat(idx2,:,:), [2 3 1]);
    T1 = pagemtimes(pagemtimes(C3op', P1), C3op);
    T2 = pagemtimes(pagemtimes(C3op, P2), C3op');
    Vflat(idx0,:,:) = permute((P0 + T1 + T2) / 3, [3 1 2]);
    Sigma = reshape(Vflat, nk, nk, Nb, Nb);
end

function [E, VEC] = diag_batch(Hk)
% eigen-decomposition at every k (ascending eigenvalues)
    [nk, ~, Nb, ~] = size(Hk);
    if exist("pageeig", "file") == 2
        Hp = permute(Hk, [3 4 1 2]);
        Hp = 0.5 * (Hp + conj(permute(Hp, [2 1 3 4])));
        [Vp, D] = pageeig(Hp, "nobalance", "vector");
        E = permute(squeeze(real(D)), [2 3 1]);
        VEC = permute(Vp, [3 4 1 2]);
        return
    end
    E = zeros(nk, nk, Nb);
    VEC = complex(zeros(nk, nk, Nb, Nb));
    for ix = 1:nk
        for iy = 1:nk
            H = squeeze(Hk(ix,iy,:,:));
            H = (H + H')/2;
            [Vv, D] = eig(H);
            [e, idx] = sort(real(diag(D)), 'ascend');
            E(ix,iy,:) = e;
            VEC(ix,iy,:,:) = Vv(:,idx);
        end
    end
end

function occ = fermi_dirac_safe(E, mu, beta)
    x = beta*(E - mu);
    occ = zeros(size(E));
    occ(x < -40) = 1;
    occ(x > 40) = 0;
    m = (x >= -40) & (x <= 40);
    occ(m) = 1 ./ (1 + exp(x(m)));
end

function rho = rho_from_eig(VEC, occ)
% rho(k) = V diag(occ) V^dagger
    Vp = permute(VEC, [3 4 1 2]);
    occ_cols = permute(occ, [4 3 1 2]);
    rho = permute(pagemtimes(Vp .* occ_cols, "none", Vp, "ctranspose"), [3 4 1 2]);
end

function mu = solve_mu(E, ne, A, beta)
% bisection for sum f(E - mu) = nk^2 * Nb/2 + ne*A
    [nk, ~, Nb] = size(E);
    Nk_tot = nk*nk;
    lo = min(E, [], 'all') - 100;
    hi = max(E, [], 'all') + 100;
    f_lo = count(lo); f_hi = count(hi);
    tries = 0;
    while f_lo*f_hi > 0 && tries < 20
        lo = lo - 100; hi = hi + 100;
        f_lo = count(lo); f_hi = count(hi);
        tries = tries + 1;
    end
    if f_lo*f_hi > 0
        error('rgssc:hartree_fock:mu', 'Failed to bracket the chemical potential.');
    end
    for it = 1:200
        mid = 0.5*(lo + hi);
        f_mid = count(mid);
        if f_lo*f_mid <= 0
            hi = mid; f_hi = f_mid; %#ok<NASGU>
        else
            lo = mid; f_lo = f_mid;
        end
        if abs(hi - lo) < 1e-10
            break;
        end
    end
    mu = 0.5*(lo + hi);

    function val = count(mu_try)
        val = sum(fermi_dirac_safe(E, mu_try, beta), 'all') - Nk_tot*(Nb/2) - ne*A;
    end
end

function [Etot, Etot0] = total_energies(H, Hn, rho)
    Ap = permute(0.5*(H + Hn), [3 4 1 2]);
    Hnp = permute(Hn, [3 4 1 2]);
    rtp = permute(permute(rho, [3 4 1 2]), [2 1 3 4]);
    Etot = real(sum(Ap .* rtp, "all"));
    Etot0 = real(sum(Hnp .* rtp, "all"));
end

function err = density_error(rho_new, rho_old)
    [nk, ~, Nb, ~] = size(rho_new);
    d = rho_new - rho_old;
    err = sum(sqrt(sum(abs(d).^2, [3 4])), "all") / ((Nb*nk)^2);
end

function order = order_summary(rho, ops)
    op = @(M) real(sum(rho .* reshape(M.', 1, 1, 8, 8), "all")) / (size(rho,1)^2);
    order = struct();
    order.O_LAF = op(ops.Sz * ops.Lz);
    order.O_QVH = op(ops.Lz);
    order.O_QAH = op(ops.Vz * ops.Lz);
    order.O_QSH = op(ops.Sz * ops.Vz * ops.Lz);
    order.O_spin = op(ops.Sz);
    order.O_valley = op(ops.Vz);
end

function gap = gap_summary(E, mu)
    below = E(E <= mu);
    above = E(E > mu);
    gap = struct('Ev_max_meV', NaN, 'Ec_min_meV', NaN, 'global_gap_meV', NaN);
    if isempty(below) || isempty(above)
        return
    end
    gap.Ev_max_meV = max(below, [], 'all');
    gap.Ec_min_meV = min(above, [], 'all');
    gap.global_gap_meV = gap.Ec_min_meV - gap.Ev_max_meV;
end
