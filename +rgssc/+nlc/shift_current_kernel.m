function [sigma_abc, out] = shift_current_kernel(Kx, Ky, U, E, Eph_list, Ef, kT, eta, opts)
%SHIFT_CURRENT_KERNEL  Shift conductivity of a 2D band structure on a k mesh.
%
%   [sigma_abc, out] = rgssc.nlc.shift_current_kernel(Kx, Ky, U, E, Eph_list, Ef, kT, eta, opts)
%
%   Evaluates the Sipe-Shkrebtii shift conductivity written with a positive
%   charge e (Phys. Rev. B 61, 5337 (2000)),
%
%     sigma^{abc}(w) = (pi g_s e^2/hbar) Int d^2k/(2pi)^2 sum_{n~=m} f_nm
%                      Im[ r^b_mn r^c_{nm;a} ] delta_L(E_m - E_n - hbar w),
%
%   with r^b_mn = i<u_m|d_kb u_n>, A^a_n = i<u_n|d_ka u_n>,
%   r^c_{mn;a} = d_ka r^c_mn - i(A^a_m - A^a_n) r^c_mn, f_nm = f_n - f_m, and the
%   Lorentzian delta_L(x) = (eta/pi)/(x^2 + eta^2) in 1/eV. With symBC = true the
%   integrand is symmetrized in (b,c), appropriate for linearly polarized light.
%
%   NOTE ON SIGN: this kernel uses +e. The physical response of electrons
%   (charge -e) is -sigma_abc; rgssc.shift_conductivity returns the physical
%   value, which is what is plotted in the paper.
%
%   Inputs
%     Kx, Ky    : Nkx x Nky Cartesian momenta in 1/Angstrom (skew meshes allowed)
%     U         : nb x nb_sel x Nkx x Nky eigenvectors (columns), smooth or not
%     E         : Nkx x Nky x nb_sel eigenvalues in eV
%     Eph_list  : photon energies hbar*w in eV
%     Ef, kT    : Fermi level and temperature in eV (kT <= 0: zero temperature)
%     eta       : Lorentzian half-width at half-maximum in eV
%     opts      : struct with optional fields
%                   band_list        bands (columns of U) used in the sum   [all]
%                   periodicFD       periodic finite differences           [false]
%                   trimBoundary     drop the mesh boundary from the sum    [true]
%                   symBC            symmetrize in (b,c)                    [true]
%                   doGaugeFix       parallel-transport gauge smoothing     [true]
%                   g_s              degeneracy factor                      [1]
%                   saveIntermediates  return r_mn, r_cov, ... in out       [false]
%                   verbose          print mesh information                 [false]
%
%   Output
%     sigma_abc : 2 x 2 x 2 x numel(Eph_list), index order (a,b,c) for
%                 J^a = sigma^{abc} E^b E^c with 1 = x, 2 = y. Units A*Angstrom/V^2
%                 (multiply by 1e-10 for A*m/V^2, by 100 for mA*nm/V^2).

    arguments
        Kx double
        Ky double
        U  {mustBeNumeric}
        E  double
        Eph_list double
        Ef double
        kT double
        eta double
        opts struct = struct()
    end

    % -------------------- options --------------------
    periodicFD = rgssc.nlc.get_opt(opts, 'periodicFD', false);
    trimBoundary = rgssc.nlc.get_opt(opts, 'trimBoundary', true);
    symBC = rgssc.nlc.get_opt(opts, 'symBC', true);
    verbose = rgssc.nlc.get_opt(opts, 'verbose', false);
    g_s = rgssc.nlc.get_opt(opts, 'g_s', 1);
    doGaugeFix = rgssc.nlc.get_opt(opts, 'doGaugeFix', true);
    saveIntermediates = rgssc.nlc.get_opt(opts, 'saveIntermediates', false);

    % -------------------- constants (SI) --------------------
    e_charge = 1.602176634e-19;
    hbar_Js = 1.054571817e-34;
    pref = pi * g_s * (e_charge^2) / hbar_Js;

    % -------------------- sizes & reshape --------------------
    [Nkx, Nky] = size(Kx);
    if ~isequal(size(Ky), [Nkx, Nky])
        error('Kx and Ky must have the same size Nkx x Nky.');
    end

    szU = size(U);
    if numel(szU) == 3
        nb = szU(1);
        nb_sel = szU(2);
        if szU(3) ~= Nkx*Nky
            error('If U is 3D, its 3rd dim must be Nkx*Nky.');
        end
        U = reshape(U, [nb, nb_sel, Nkx, Nky]);
    elseif numel(szU) == 4
        nb = szU(1);
        nb_sel = szU(2);
        if szU(3) ~= Nkx || szU(4) ~= Nky
            error('U must be nb x nb_sel x Nkx x Nky.');
        end
    else
        error('U must be 4D or 3D.');
    end

    if ~isequal(size(E), [Nkx, Nky, nb_sel])
        if isequal(size(E), [Nkx*Nky, nb_sel])
            E = reshape(E, [Nkx, Nky, nb_sel]);
        else
            error('E must be Nkx x Nky x nb_sel (or (Nkx*Nky) x nb_sel).');
        end
    end

    % optional selection of the bands entering the sum
    band_list = rgssc.nlc.get_opt(opts, 'band_list', []);
    if ~isempty(band_list)
        band_list = band_list(:).';
        if any(mod(band_list,1) ~= 0)
            error('opts.band_list must contain integer indices.');
        end
        if any(band_list < 1) || any(band_list > nb_sel)
            error('opts.band_list index out of range. Current nb_sel=%d.', nb_sel);
        end
        U = U(:, band_list, :, :);
        E = E(:, :, band_list);
        nb_sel = numel(band_list);
    end

    Eph_list = Eph_list(:).';
    Nw = numel(Eph_list);

    % -------------------- skew-grid finite differences --------------------
    ops = rgssc.nlc.skewgrid_ops(Kx, Ky, periodicFD, trimBoundary);

    if verbose
        fprintf('[shift_current_kernel] Nkx=%d Nky=%d nb=%d nb_sel=%d\n', Nkx, Nky, nb, nb_sel);
        fprintf('[shift_current_kernel] dk1=(%.6e, %.6e), dk2=(%.6e, %.6e), det(J)=%.6e\n', ...
            ops.dk1(1), ops.dk1(2), ops.dk2(1), ops.dk2(2), ops.detJ);
    end

    % -------------------- gauge smoothing --------------------
    if doGaugeFix
        Ug = rgssc.nlc.gauge_fix_parallel_transport(U);
    else
        Ug = U;
    end

    ix_list = ops.ix_list;
    iy_list = ops.iy_list;

    % 1) eigenvector derivatives in Cartesian directions
    [du_x, du_y] = ops.fd_du(Ug);

    % 2) intraband connection A_n and interband connection r_mn
    A_diag = zeros(Nkx, Nky, nb_sel, 2);
    r_mn = zeros(Nkx, Nky, nb_sel, nb_sel, 2, 'like', Ug);

    for ix = ix_list
        for iy = iy_list
            U0 = squeeze(Ug(:,:,ix,iy));
            dux = squeeze(du_x(:,:,ix,iy));
            duy = squeeze(du_y(:,:,ix,iy));

            Ax = 1i * diag(U0' * dux);
            Ay = 1i * diag(U0' * duy);
            A_diag(ix,iy,:,1) = real(Ax);
            A_diag(ix,iy,:,2) = real(Ay);

            r_mn(ix,iy,:,:,1) = 1i * (U0' * dux);
            r_mn(ix,iy,:,:,2) = 1i * (U0' * duy);
        end
    end

    off = ones(nb_sel) - eye(nb_sel);
    r_mn = r_mn .* reshape(off, [1,1,nb_sel,nb_sel,1]);
    r_mn = rgssc.nlc.hermitianize_rmn(r_mn);
    r_mn = r_mn .* reshape(off, [1,1,nb_sel,nb_sel,1]);

    % 3) derivatives of r_mn
    dr = ops.fd_rmn(r_mn);

    % 4) generalized derivative r_{mn;a} = d_a r_mn - i(A_m - A_n) r_mn
    r_cov = zeros(size(dr), 'like', dr);
    for a = 1:2
        Amm = reshape(A_diag(:,:,:,a), [Nkx, Nky, nb_sel, 1]);
        Ann = reshape(A_diag(:,:,:,a), [Nkx, Nky, 1, nb_sel]);
        dA = Amm - Ann;
        for c = 1:2
            r_cov(:,:,:,:,c,a) = dr(:,:,:,:,c,a) - 1i * dA .* r_mn(:,:,:,:,c);
        end
    end

    % 5) occupations
    f_n = rgssc.nlc.fermi_dirac(E, Ef, kT);

    % 6) k sum
    sigma_abc = zeros(2,2,2,Nw);

    for ix = ix_list
        for iy = iy_list
            Ek = squeeze(E(ix,iy,:));
            fk = squeeze(f_n(ix,iy,:));

            for n = 1:nb_sel
                for m = 1:nb_sel
                    if m == n
                        continue;
                    end

                    dE = Ek(m) - Ek(n);
                    f_nm = fk(n) - fk(m);
                    if abs(f_nm) < 1e-14
                        continue;
                    end

                    delta_w = (1/pi) * eta ./ ((dE - Eph_list).^2 + eta^2);

                    for a = 1:2
                        for b = 1:2
                            for c = 1:2
                                I1 = imag(r_mn(ix,iy,m,n,b) * r_cov(ix,iy,n,m,c,a));
                                if symBC
                                    I2 = imag(r_mn(ix,iy,m,n,c) * r_cov(ix,iy,n,m,b,a));
                                    I = 0.5 * (I1 + I2);
                                else
                                    I = I1;
                                end
                                sigma_abc(a,b,c,:) = sigma_abc(a,b,c,:) + ...
                                    reshape(pref * f_nm * (I * ops.w_k) .* delta_w, [1,1,1,Nw]);
                            end
                        end
                    end
                end
            end
        end
    end

    % -------------------- outputs --------------------
    if nargout > 1
        out = struct();
        out.dk1 = ops.dk1;
        out.dk2 = ops.dk2;
        out.J = ops.J;
        out.w_k = ops.w_k;
        out.pref = pref;
        out.ix_list = ix_list;
        out.iy_list = iy_list;
        out.band_list = band_list;
        if saveIntermediates
            out.E = E;
            out.Ug = Ug;
            out.A_diag = A_diag;
            out.r_mn = r_mn;
            out.dr = dr;
            out.r_cov = r_cov;
        end
    end
end
