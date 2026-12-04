function hU = interlayer_potential(kx, ky, swm)
%INTERLAYER_POTENTIAL  Displacement-field term of the two-band model per unit U_ext.
%
%   hU = rgssc.interlayer_potential(kx, ky, swm)
%
%   Returns the scalar function g(k) such that the displacement-field term of
%   the two-band Hamiltonian (basis A_1, B_N) is U_ext * g(k) * sigma_z,
%
%     g(k) = (1/2) [ sum_{n=0}^{N-2} (1 - 2n/(N-1)) (v0 p/gamma1)^(2n) ] / r_N,
%     r_N  = sum_{n=0}^{N-1} (v0 p/gamma1)^(2n),
%
%   with U_ext the potential difference between the two outermost layers.
%   g depends only on |k| and is the same in both valleys and both spins.
%   This is the form used in the paper's calculations; note that the sum runs
%   to n = N-2 (the n = N-1 term, -(v0 p/gamma1)^(2N-2), is omitted; it
%   contributes ~0.2% of U_ext/2 at the band edge of N = 5).
%
%   Inputs as in rgssc.two_band_hamiltonian; output has size(kx).

    arguments
        kx double
        ky double
        swm struct
    end

    N = swm.N;
    hv0a = sqrt(3)/2 * swm.gamma0;
    gm1 = swm.gamma1;

    x = abs(hv0a * (kx - 1i*ky) / gm1);     % v0 p / gamma1 (valley independent)

    r_gap = zeros(size(kx));
    for n = 0:(N-2)
        r_gap = r_gap + (1 - 2*n/(N-1)) * (x.^(2*n));
    end
    rN = (x.^(2*N) - 1) ./ (x.^2 - 1);

    hU = 0.5 * r_gap ./ rN;
end
