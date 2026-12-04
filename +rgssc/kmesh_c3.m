function mesh = kmesh_c3(nk, kmax, a_lat_cm)
%KMESH_C3  C3-compatible (60-degree skew) k mesh around a valley centre.
%
%   mesh = rgssc.kmesh_c3(nk, kmax, a_lat_cm)
%
%   nk       : odd number of points along each mesh direction
%   kmax     : half-width of the mesh in units of 1/a (|k| along the mesh axes)
%   a_lat_cm : graphene lattice constant in cm (2.46e-8)
%
%   Fields of mesh:
%     kx, ky   : nk x nk momenta in units of 1/a (kx = t1 + t2/2, ky = sqrt(3) t2/2)
%     dk       : step of the reduced coordinates t1, t2
%     A        : real-space area (cm^2) corresponding to the discrete k sum,
%                A = (2 pi a/dk)^2 * 2/sqrt(3)
%     c3_x, c3_y : indices of the C3 partner of each mesh point (1-based;
%                points whose partner lies outside the mesh carry out-of-range
%                indices and are skipped by the C3 symmetrizer)

    arguments
        nk (1,1) double {mustBeInteger, mustBePositive}
        kmax (1,1) double {mustBePositive}
        a_lat_cm (1,1) double {mustBePositive} = 2.46e-8
    end
    if nk < 3 || mod(nk, 2) ~= 1
        error('nk must be an odd integer >= 3.');
    end

    dk = 2*kmax/(nk-1);
    t = linspace(-kmax, kmax, nk);
    [tgx, tgy] = meshgrid(t, t);

    kx = tgx + 0.5 * tgy;
    ky = (sqrt(3)/2) * tgy;
    A = (2*pi*a_lat_cm/dk)^2 * (2/sqrt(3));

    % C3 partner indices
    [I, J] = meshgrid(0:nk-1, 0:nk-1);
    tr_x0 = I - (nk-1)/2;
    tr_y0 = J - (nk-1)/2;

    tr_x1 = tr_x0 + 0.5 * tr_y0;
    tr_y1 = (sqrt(3)/2) * tr_y0;

    tr_x2 = tr_x1 * (-1/2)       + tr_y1 * (-sqrt(3)/2);
    tr_y2 = tr_x1 * ( sqrt(3)/2) + tr_y1 * (-1/2);

    c3_x = round(tr_x2 - (1/sqrt(3)) * tr_y2 + (nk-1)/2) + 1;
    c3_y = round((2/sqrt(3)) * tr_y2 + (nk-1)/2) + 1;

    mesh = struct('nk', nk, 'kmax', kmax, 'dk', dk, 'kx', kx, 'ky', ky, ...
        'A', A, 'c3_x', c3_x, 'c3_y', c3_y, 'a_lat_cm', a_lat_cm);
end
