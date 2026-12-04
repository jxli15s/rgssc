%EXAMPLE_BANDS  Non-interacting two-band bands of rhombohedral pentalayer graphene.
%
%   Bands of h_K(k) + U_ext g(k) sigma_z along k_x (zigzag) and k_y (armchair)
%   through the K point, for several interlayer potentials U_ext.
%   Run from the repository root:  run examples/example_bands.m

addpath(fileparts(fileparts(mfilename('fullpath'))));

swm = rgssc.swm_parameters(5);
a_ang = 2.46;                                   % lattice constant (Angstrom)
k = linspace(-0.04, 0.04, 801) * a_ang;         % |k| up to 0.04 1/Angstrom, in units of 1/a
U_list = [0, 10, 20];                           % meV

figure('Name', 'Two-band model, N = 5');
dirs = {'k_x (zigzag)', 'k_y (armchair)'};
cols = lines(numel(U_list));
for d = 1:2
    subplot(1, 2, d); hold on;
    if d == 1
        kx = k; ky = zeros(size(k));
    else
        kx = zeros(size(k)); ky = k;
    end
    h = squeeze(rgssc.two_band_hamiltonian(kx(:), ky(:), +1, swm));   % n x 2 x 2
    g = rgssc.interlayer_potential(kx(:), ky(:), swm);
    for iu = 1:numel(U_list)
        U = U_list(iu);
        a = real(h(:,1,1)) + U*g;
        b = real(h(:,2,2)) - U*g;
        r = sqrt(((a - b)/2).^2 + abs(h(:,1,2)).^2);
        plot(k/a_ang, (a + b)/2 - r, 'Color', cols(iu,:), 'DisplayName', sprintf('U_{ext} = %g meV', U));
        plot(k/a_ang, (a + b)/2 + r, 'Color', cols(iu,:), 'HandleVisibility', 'off');
    end
    xlabel([dirs{d} ' (1/' char(197) ')']);
    ylabel('E (meV)');
    ylim([-40 40]); box on;
    title(sprintf('K valley, %s', dirs{d}));
    if d == 1, legend('Location', 'south'); end
end
