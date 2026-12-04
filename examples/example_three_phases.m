%EXAMPLE_THREE_PHASES  Charge and spin shift currents of the LAF, FIM and QVH states.
%
%   Solves the Hartree-Fock problem at three interlayer potentials and computes the
%   spin-resolved shift conductivity sigma_{y,yy}(w), cf. Fig. 2e-g of the paper:
%     U_ext =  0 meV  layer antiferromagnet (LAF): pure spin shift current
%     U_ext = 10 meV  ferrimagnet (FIM): spin-polarized, spin-split resonances
%     U_ext = 15 meV  quantum valley Hall (QVH): spin-degenerate charge current
%
%   A 201 x 201 mesh is used so that the example runs in about a minute; the paper
%   used finer meshes (Methods), which shift the resonances by a fraction of a meV
%   and sharpen them. Run from the repository root:  run examples/example_three_phases.m

addpath(fileparts(fileparts(mfilename('fullpath'))));

phases = struct('name', {'LAF', 'FIM', 'QVH'}, 'U', {0, 10, 15}, 'seed', {"LAF", "LAF", "QVH"});
nk = 201;                                % paper: 501 (Fig. 3), 2001 (Fig. 2)
Eph = linspace(0, 0.05, 1000);           % photon energy (eV)

figure('Name', 'Spin-resolved shift conductivity');
for ip = 1:numel(phases)
    ph = phases(ip);
    res = rgssc.hartree_fock(U_ext=ph.U, Seed=ph.seed, nk=nk, verbose=false);
    sc = rgssc.shift_conductivity(res, Eph=Eph, verbose=false);

    s_tot = squeeze(sc.total(2,2,2,:)) * sc.to_mA_nm;   % mA nm / V^2
    s_up = squeeze(sc.up(2,2,2,:)) * sc.to_mA_nm;
    s_dn = squeeze(sc.dn(2,2,2,:)) * sc.to_mA_nm;

    [~, iu] = max(abs(s_up)); [~, id] = max(abs(s_dn));
    fprintf(['%s (U_ext = %2g meV): converged=%d, O_LAF=% .3f, O_QVH=% .3f, global gap %.2f meV\n' ...
             '   spin-up peak % .1f mA nm/V^2 at %.2f meV, spin-down peak % .1f at %.2f meV\n'], ...
        ph.name, ph.U, res.converged, res.order.O_LAF, res.order.O_QVH, res.gap.global_gap_meV, ...
        s_up(iu), 1e3*Eph(iu), s_dn(id), 1e3*Eph(id));

    subplot(numel(phases), 1, ip); hold on; box on;
    plot(1e3*Eph, s_tot, 'k', 'LineWidth', 1.2, 'DisplayName', 'charge');
    plot(1e3*Eph, s_up, 'r', 'DisplayName', 'spin \uparrow');
    plot(1e3*Eph, s_dn, 'b--', 'DisplayName', 'spin \downarrow');
    ylabel('\sigma_{y,yy} (mA nm/V^2)');
    title(sprintf('%s, U_{ext} = %g meV', ph.name, ph.U));
    if ip == 1, legend('Location', 'northeast'); end
end
xlabel('$\hbar\omega$ (meV)', 'Interpreter', 'latex');
