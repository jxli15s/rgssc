function [U, E] = diag_mesh(Hk, opts)
%DIAG_MESH  Diagonalize a Hamiltonian at every point of a 2D k mesh.
%
%   [U, E] = rgssc.nlc.diag_mesh(Hk, opts)
%
%   Hk : nb x nb x Nkx x Nky Hamiltonian
%   opts.band_list (optional) : indices (after ascending sort) of the bands kept
%   U  : nb x nb_sel x Nkx x Nky eigenvectors (columns)
%   E  : Nkx x Nky x nb_sel eigenvalues, ascending

    arguments
        Hk {mustBeNumeric}
        opts struct = struct()
    end

    [nb, nb2, Nkx, Nky] = size(Hk);
    if nb ~= nb2
        error('Hk must be nb x nb x Nkx x Nky.');
    end

    band_list = rgssc.nlc.get_opt(opts, 'band_list', 1:nb);
    band_list = band_list(:).';
    nb_sel = numel(band_list);

    itotal = Nkx * Nky;
    Utmp = zeros(nb, nb_sel, itotal, 'like', Hk);
    Etmp = zeros(itotal, nb_sel);

    for ll = 1:itotal
        [ix, iy] = ind2sub([Nkx, Nky], ll);
        H = Hk(:,:,ix,iy);
        H = (H + H') / 2;

        [V, D] = eig(H);
        evals = real(diag(D));
        [evals, ind] = sort(evals, 'ascend');
        V = V(:, ind);

        Etmp(ll,:) = evals(band_list);
        Utmp(:,:,ll) = V(:, band_list);
    end

    U = reshape(Utmp, [nb, nb_sel, Nkx, Nky]);
    E = reshape(Etmp, [Nkx, Nky, nb_sel]);
end
