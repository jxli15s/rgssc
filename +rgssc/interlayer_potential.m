function hU = interlayer_potential(kx, ky, swm, opts)
%INTERLAYER_POTENTIAL  Displacement-field term of the two-band model per unit U_ext.
%
%   hU = rgssc.interlayer_potential(kx, ky, swm)
%   hU = rgssc.interlayer_potential(kx, ky, swm, Tau=tau, SecondOrderGamma3=true)
%
%   Returns the scalar function g(k) such that the displacement-field term of
%   the two-band Hamiltonian (basis A_1, B_N) is U_ext * g(k) * sigma_z,
%
%     g(k) = (1/2) [ sum_{n=0}^{N-2} (1 - 2n/(N-1)) (v0 p/gamma1)^(2n) ] / r_N,
%     r_N  = sum_{n=0}^{N-1} (v0 p/gamma1)^(2n),
%
%   with U_ext the potential difference between the two outermost layers.
%   (v0 p/gamma1)^(2n)/r_N is the weight of the low-energy A_1 state on layer
%   n+1 and (1 - 2n/(N-1)) U_ext/2 the potential of that layer, so g is the
%   layer-averaged potential; g(0) = 1/2.
%   By default g depends only on |k| and is the same in both valleys and both
%   spins. This is the form used in the paper's calculations; note that the sum
%   runs to n = N-2 (the n = N-1 term, -(v0 p/gamma1)^(2N-2), is omitted; it
%   contributes ~0.2% of U_ext/2 at the band edge of N = 5).
%
%   Name-value options
%     Tau               (+1)     valley index (+1 = K, -1 = K'); matters only
%                                with SecondOrderGamma3 = true
%     SecondOrderGamma3 (false)  add the second-order gamma3 term of Methods
%                                Eq. (6), v3 U_ext cos(3 phi)[v0^4 p^5/gamma1^5
%                                + 3 v0^6 p^7/gamma1^7] sigma_z (N = 5 only),
%                                divided by r_N; this term is odd in the valley
%
%   Inputs as in rgssc.two_band_hamiltonian; output has size(kx).

    arguments
        kx double
        ky double
        swm struct
        opts.Tau (1,1) double {mustBeMember(opts.Tau, [-1, 1])} = 1
        opts.SecondOrderGamma3 (1,1) logical = false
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

    if opts.SecondOrderGamma3
        if N ~= 5
            error('rgssc:interlayer_potential:N', ...
                'SecondOrderGamma3 is implemented for N = 5 only (Methods Eq. (6)).');
        end
        hv3a = sqrt(3)/2 * swm.gamma3;
        Pi = opts.Tau*kx + 1i*ky;
        x2 = x.^2;
        % with Re(pi^3) = p^3 cos(3 phi):
        % v3 cos(3 phi) [v0^4 p^5/gamma1^5 + 3 v0^6 p^7/gamma1^7] = (v3 v0^2/gamma1^3) Re(pi^3) (x^2 + 3 x^4)
        hU = hU + hv3a*hv0a^2/gm1^3 * real(Pi.^3) .* (x2 + 3*x2.^2) ./ rN;
    end
end
