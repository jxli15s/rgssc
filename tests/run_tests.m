function results = run_tests()
%RUN_TESTS  Quick tests of the rgssc package (about 15 s).
%
%   From the repository root:   addpath(pwd); results = run_tests();
%   (run_tests lives in tests/, so add that folder too or cd into it.)
%
%   Checks
%     1. exact symmetries of the two-band model (Hermiticity, time reversal,
%        mirror M_x, threefold rotation C3)
%     2. Hartree-Fock: LAF ground state at U_ext = 0 and QVH state at U_ext = 15 meV
%     3. symmetry-enforced rules for the shift current (Table 1 / Eq. (2)):
%        no charge current in the LAF state, spin-degenerate response in QVH
%     4. regression values on a small mesh (guards against accidental changes)
%     5. optional second-order gamma3 terms: symmetries and agreement with
%        Methods Eq. (6) written out independently

    here = fileparts(mfilename('fullpath'));
    addpath(fileparts(here));          % repository root (contains +rgssc)

    tests = {@test_model_symmetries, @test_hartree_fock_phases, ...
             @test_shift_current_rules, @test_regression_values, ...
             @test_second_order_gamma3};
    results = struct('name', {}, 'passed', {}, 'message', {});
    for i = 1:numel(tests)
        name = func2str(tests{i});
        try
            tests{i}();
            results(end+1) = struct('name', name, 'passed', true, 'message', ""); %#ok<AGROW>
            fprintf('PASS  %s\n', name);
        catch err
            results(end+1) = struct('name', name, 'passed', false, 'message', string(err.message)); %#ok<AGROW>
            fprintf('FAIL  %s: %s\n', name, err.message);
        end
    end
    fprintf('%d/%d tests passed\n', sum([results.passed]), numel(results));
end

function test_model_symmetries()
    swm = rgssc.swm_parameters(5);
    rng(1);
    kx = 0.08*(2*rand(40,1) - 1);
    ky = 0.08*(2*rand(40,1) - 1);
    hK = squeeze(rgssc.two_band_hamiltonian(kx, ky, +1, swm));     % 40 x 2 x 2
    hKp = squeeze(rgssc.two_band_hamiltonian(kx, ky, -1, swm));

    % Hermiticity
    assert(max(abs(hK(:,1,2) - conj(hK(:,2,1)))) < 1e-12, 'H_K is not Hermitian');

    % spinless time reversal: h_K'(k) = conj(h_K(-k))
    hKm = squeeze(rgssc.two_band_hamiltonian(-kx, -ky, +1, swm));
    assert(max(abs(hKp(:) - conj(hKm(:)))) < 1e-10, 'time-reversal relation fails');

    % mirror M_x (x -> -x, K <-> K', sublattices kept): h_K'(-kx, ky) = h_K(kx, ky)
    hKpm = squeeze(rgssc.two_band_hamiltonian(-kx, ky, -1, swm));
    assert(max(abs(hKpm(:) - hK(:))) < 1e-10, 'mirror relation fails');

    % C3: spectrum invariant under a 120-degree rotation of k
    c = cos(2*pi/3); s = sin(2*pi/3);
    hR = squeeze(rgssc.two_band_hamiltonian(c*kx - s*ky, s*kx + c*ky, +1, swm));
    e1 = sort(eig2(hK), 2); e2 = sort(eig2(hR), 2);
    assert(max(abs(e1(:) - e2(:))) < 1e-9, 'C3 symmetry of the spectrum fails');

    % displacement-field term: g(0) = 1/2, valley independent by construction
    g0 = rgssc.interlayer_potential(0, 0, swm);
    assert(abs(g0 - 0.5) < 1e-14, 'interlayer potential g(0) ~= 1/2');
end

function e = eig2(h)
% eigenvalues of a stack of 2 x 2 Hermitian matrices (n x 2 x 2)
    a = real(h(:,1,1)); d = real(h(:,2,2)); b = h(:,1,2);
    r = sqrt(((a - d)/2).^2 + abs(b).^2);
    e = [(a + d)/2 - r, (a + d)/2 + r];
end

function test_hartree_fock_phases()
    laf = rgssc.hartree_fock(U_ext=0, Seed="LAF", nk=61, verbose=false);
    assert(laf.converged, 'LAF run did not converge');
    assert(abs(laf.order.O_LAF) > 0.5, 'no layer-antiferromagnetic order at U_ext = 0');
    assert(abs(laf.order.O_QVH) < 1e-8, 'net layer polarization in the LAF state');
    assert(laf.gap.global_gap_meV > 1, 'LAF state is not gapped');

    qvh = rgssc.hartree_fock(U_ext=15, Seed="QVH", nk=61, verbose=false);
    assert(qvh.converged, 'QVH run did not converge');
    assert(abs(qvh.order.O_LAF) < 1e-8, 'spin-dependent order in the QVH state');
    assert(abs(qvh.order.O_QVH) > 0.5, 'no layer polarization in the QVH state');
end

function test_shift_current_rules()
    Eph = linspace(0, 0.06, 200);
    laf = rgssc.hartree_fock(U_ext=0, Seed="LAF", nk=61, verbose=false);
    sc = rgssc.shift_conductivity(laf, Eph=Eph, verbose=false);
    up = squeeze(sc.up(2,2,2,:)); tot = squeeze(sc.total(2,2,2,:));
    assert(max(abs(up)) > 0, 'vanishing spin-resolved response in LAF');
    assert(max(abs(tot)) < 1e-6*max(abs(up)), 'LAF state carries a charge shift current');

    qvh = rgssc.hartree_fock(U_ext=15, Seed="QVH", nk=61, verbose=false);
    sq = rgssc.shift_conductivity(qvh, Eph=Eph, verbose=false);
    upq = squeeze(sq.up(2,2,2,:)); dnq = squeeze(sq.dn(2,2,2,:));
    assert(max(abs(upq - dnq)) < 1e-6*max(abs(upq)), 'QVH response is not spin degenerate');
end

function test_regression_values()
    % Reference numbers produced by this package and, identically, by the
    % original code used for the paper (nk = 61, kmax = 0.15, eta = 0.1 meV,
    % 400 photon energies in [0, 100] meV), U_ext = 10 meV (FIM).
    Eph = linspace(0, 0.1, 400);
    res = rgssc.hartree_fock(U_ext=10, Seed="LAF", nk=61, verbose=false);
    sc = rgssc.shift_conductivity(res, Eph=Eph, verbose=false);
    [~, i0] = max(abs(sc.total(2,2,2,:)));
    assert(abs(1e3*Eph(i0) - 13.0326) < 1e-3, 'resonance moved: %.4f meV', 1e3*Eph(i0));
    ref_total = -1.8416;          % A*Angstrom/V^2
    assert(abs(sc.total(2,2,2,i0) - ref_total) < 1e-3*abs(ref_total), ...
        'total sigma_yyy at the resonance changed: %.6f', sc.total(2,2,2,i0));
    assert(abs(res.mu - 1611.447531178840) < 1e-6, 'chemical potential changed: %.12f', res.mu);
end

function test_second_order_gamma3()
    swm = rgssc.swm_parameters(5);
    rng(3);
    kx = 0.08*(2*rand(40,1) - 1);
    ky = 0.08*(2*rand(40,1) - 1);
    H = @(kx, ky, tau) squeeze(rgssc.two_band_hamiltonian(kx, ky, tau, swm, SecondOrderGamma3=true));
    G = @(kx, ky, tau) rgssc.interlayer_potential(kx, ky, swm, Tau=tau, SecondOrderGamma3=true);
    U = 15;
    full = @(kx, ky, tau) H(kx, ky, tau) + U*cat(3, cat(2, G(kx,ky,tau), 0*kx), cat(2, 0*kx, -G(kx,ky,tau)));

    hK = full(kx, ky, +1);
    % Hermiticity, time reversal, mirror M_x, C3 spectrum
    assert(max(abs(hK(:,1,2) - conj(hK(:,2,1)))) < 1e-12, '2nd order: H_K is not Hermitian');
    d = full(kx, ky, -1) - conj(full(-kx, -ky, +1));
    assert(max(abs(d(:))) < 1e-10, '2nd order: time-reversal relation fails');
    d = full(-kx, ky, -1) - hK;
    assert(max(abs(d(:))) < 1e-10, '2nd order: mirror relation fails');
    c = cos(2*pi/3); s = sin(2*pi/3);
    e1 = sort(eig2(hK), 2); e2 = sort(eig2(full(c*kx - s*ky, s*kx + c*ky, +1)), 2);
    assert(max(abs(e1(:) - e2(:))) < 1e-9, '2nd order: C3 symmetry of the spectrum fails');

    % Methods Eqs. (5)-(6) written out directly (U sum to n = 3, as in the code)
    cc = sqrt(3)/2; g0 = swm.gamma0; g1 = swm.gamma1; g2 = swm.gamma2;
    g3 = swm.gamma3; g4 = swm.gamma4;
    for tau = [1, -1]
        Pi = tau*kx + 1i*ky; p = abs(Pi); phi = angle(Pi);
        v0p = cc*g0*p; v3p = cc*g3*p; v4p = cc*g4*p; x = v0p/g1;
        r = 1 + x.^2 + x.^4 + x.^6 + x.^8;
        b = 3*g2/2 - 4*v0p.*v3p/g1;
        a2 = 3*v0p.*v3p/g1^2 - g2/g1;
        h12 = (cc*g0*conj(Pi)).^5/g1^4 + b.*(cc*g0*conj(Pi)).^2/g1^2 + a2.*(cc*g3*Pi);
        s0 = swm.delta - 2*v0p.*v4p/g1.*(1 + x.^2 + x.^4 + x.^6) ...
             + 2*v0p.*v3p.*v4p/g1^2.*cos(3*phi).*(1 + 3*x.^2 + 5*x.^4);
        sz = U/2*(1 + x.^2/2 - x.^6/2) + v3p*U.*cos(3*phi).*(v0p.^4/g1^5 + 3*v0p.^6/g1^7);
        ref = cat(3, cat(2, (s0 + sz)./r, conj(h12)./r), cat(2, h12./r, (s0 - sz)./r));
        d = full(kx, ky, tau) - ref;
        assert(max(abs(d(:))) < 1e-9, '2nd order: mismatch with Methods Eq. (6) (tau = %d)', tau);
    end

    % default (paper) model is unchanged: the extra terms are off unless requested
    d = squeeze(rgssc.two_band_hamiltonian(kx, ky, 1, swm)) - squeeze(rgssc.two_band_hamiltonian(kx, ky, 1, swm, SecondOrderGamma3=false));
    assert(max(abs(d(:))) == 0, 'default model changed');
end
