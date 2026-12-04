function sc = shift_conductivity(res, opts)
%SHIFT_CONDUCTIVITY  Flavour-resolved shift conductivity from a Hartree-Fock solution.
%
%   sc = rgssc.shift_conductivity(res, Name=Value, ...)
%
%   res is the output of rgssc.hartree_fock. Because the converged states have no
%   spin or valley coherence, the HF Hamiltonian is split into its four 2 x 2
%   spin-valley blocks, each block is diagonalized on the mesh, and the
%   two-band shift conductivity sigma^{abc}_{tau,s}(w) of every block is evaluated
%   with rgssc.nlc.shift_current_kernel (Methods, Eqs. (10)-(12)).
%
%   Name-value options (defaults: values used in the paper)
%     Eph    (linspace(0, 0.1, 1000))  photon energies hbar*w (eV)
%     eta    (1e-4)                     Lorentzian half-width at half-maximum (eV)
%     kT     (0)                        temperature (eV); 0 = zero temperature
%     verbose(true)
%
%   Output struct sc:
%     Eph          photon energies (eV)
%     names        ["K_up","K_dn","Kp_up","Kp_dn"]
%     sigma        2 x 2 x 2 x numel(Eph) x 4, sigma(a,b,c,:,f) for flavour f;
%                  index 1 = x (zigzag), 2 = y (armchair); units A*Angstrom/V^2
%     total        sum over the four flavours (charge shift conductivity)
%     up, dn       spin-resolved sums over the two valleys
%     yyy          numel(Eph) x 4, sigma_{y,yy} of each flavour (A*Angstrom/V^2)
%     to_mA_nm     conversion factor to mA*nm/V^2 (= 100)
%     Ef           Fermi level used (eV)
%
%   SIGN CONVENTION: rgssc.nlc.shift_current_kernel evaluates the Sipe-Shkrebtii
%   expression with a positive charge e. The physical response of electrons
%   (charge -e) is its negative, and that physical value is returned here; it is
%   the quantity plotted in Figs. 2 and 3 of the paper.

    arguments
        res struct
        opts.Eph double = linspace(0.0, 0.1, 1000)
        opts.eta (1,1) double = 1e-4
        opts.kT (1,1) double = 0
        opts.verbose (1,1) logical = true
    end

    names = ["K_up", "K_dn", "Kp_up", "Kp_dn"];
    idx = struct('K_up', 1:2, 'Kp_up', 3:4, 'K_dn', 5:6, 'Kp_dn', 7:8);

    % mesh in Cartesian 1/Angstrom, Hamiltonian in eV
    a_ang = res.mesh.a_lat_cm * 1e8;
    Kx = res.mesh.kx / a_ang;
    Ky = res.mesh.ky / a_ang;
    H_eV = res.H / 1000;

    % diagonalize each flavour block
    Ub = cell(1, 4);
    Eb = cell(1, 4);
    for f = 1:4
        ii = idx.(names(f));
        Hb = permute(H_eV(:,:,ii,ii), [3, 4, 1, 2]);       % 2 x 2 x Nkx x Nky
        [Ub{f}, Eb{f}] = rgssc.nlc.diag_mesh(Hb, struct('band_list', 1:2));
    end

    % charge neutrality: half filling of the eight bands
    allE = [];
    for f = 1:4
        allE = [allE; Eb{f}(:)]; %#ok<AGROW>
    end
    Ef = rgssc.nlc.calculate_ef(allE, 0.5);

    kopts = struct('band_list', 1:2, 'periodicFD', false, 'trimBoundary', true, ...
        'symBC', true, 'doGaugeFix', true, 'g_s', 1, 'saveIntermediates', false, ...
        'verbose', false);

    Nw = numel(opts.Eph);
    sigma = zeros(2, 2, 2, Nw, 4);
    for f = 1:4
        if opts.verbose
            fprintf('[rgssc.shift_conductivity] flavour %s\n', names(f));
        end
        sigma_raw = rgssc.nlc.shift_current_kernel(Kx, Ky, Ub{f}, Eb{f}, ...
            opts.Eph, Ef, opts.kT, opts.eta, kopts);
        sigma(:,:,:,:,f) = -sigma_raw;     % physical sign (electron charge -e)
    end

    sc = struct();
    sc.Eph = opts.Eph(:).';
    sc.names = names;
    sc.sigma = sigma;
    sc.total = sum(sigma, 5);
    sc.up = sigma(:,:,:,:,1) + sigma(:,:,:,:,3);
    sc.dn = sigma(:,:,:,:,2) + sigma(:,:,:,:,4);
    sc.yyy = squeeze(sigma(2,2,2,:,:));
    sc.to_mA_nm = 100;
    sc.Ef = Ef;
    sc.eta = opts.eta;
    sc.kT = opts.kT;
    sc.units = "A*Angstrom/V^2 (x100 -> mA*nm/V^2); physical sign (electron charge -e)";
end
