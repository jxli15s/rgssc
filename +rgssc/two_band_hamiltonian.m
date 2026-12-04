function H = two_band_hamiltonian(kx, ky, tau, swm)
%TWO_BAND_HAMILTONIAN  Two-band effective Hamiltonian of N-layer rhombohedral graphene.
%
%   H = rgssc.two_band_hamiltonian(kx, ky, tau, swm)
%
%   One spin, one valley, in the low-energy sublattice basis (A_1, B_N).
%
%   Inputs
%     kx, ky : arrays (same size) of momenta measured from the valley centre,
%              in units of 1/a (a = 2.46 Angstrom is the graphene lattice constant);
%              x (y) is the zigzag (armchair) direction
%     tau    : valley index, +1 for K and -1 for K'
%     swm    : parameters from rgssc.swm_parameters (meV)
%
%   Output
%     H : [size(kx), 2, 2] complex array in meV
%
%   Model (pi = tau*kx + i*ky, v_i p -> (sqrt(3)/2) gamma_i |pi| in these units):
%     H = r_N^{-1} [ H_ch + H_s + H_tr ],
%       H_ch = (v0^N/(-gamma1)^(N-1)) [[0, (pi^dag)^N]; [pi^N, 0]]   (sign as coded)
%       H_s  = [delta - (2 v0 v4 p^2/gamma1) sum_{n=0}^{N-2} (v0 p/gamma1)^(2n)] sigma_0
%       H_tr = [((N-2)/2) gamma2 - (N-1) v0 v3 p^2/gamma1] (v0/(-gamma1))^(N-3)
%              [[0, (pi^dag)^(N-3)]; [pi^(N-3), 0]]
%       r_N  = sum_{n=0}^{N-1} (v0 p/gamma1)^(2n)
%   For N = 5 this is the chiral, gamma4/delta, and trigonal-warping
%   (gamma2, first order in gamma3) part of Eq. (6) of the Methods, with the
%   normalization of Eq. (5). These are exactly the terms used for the
%   Hartree-Fock and shift-current results of the paper; the second-order
%   gamma3 corrections listed in Eq. (6) were not included in those calculations.
%   The displacement-field term is built separately by rgssc.interlayer_potential.

    arguments
        kx double
        ky double
        tau (1,1) double {mustBeMember(tau, [-1, 1])}
        swm struct
    end
    if ~isequal(size(kx), size(ky))
        error('kx and ky must have the same size.');
    end

    N = swm.N;
    hv0a = sqrt(3)/2 * swm.gamma0;
    hv3a = sqrt(3)/2 * swm.gamma3;
    hv4a = sqrt(3)/2 * swm.gamma4;
    gm1 = swm.gamma1;
    gm2 = swm.gamma2;
    delta = swm.delta;

    Pi = tau*kx + 1i*ky;

    x2 = abs(hv0a * Pi / gm1).^2;
    rN = (x2.^N - 1) ./ (x2 - 1);          % = sum_{n=0}^{N-1} x2^n
    rNm1 = (x2.^(N-1) - 1) ./ (x2 - 1);    % = sum_{n=0}^{N-2} x2^n

    % chiral term
    H12 = (-gm1) * (hv0a * conj(Pi) / (-gm1)).^N;
    H21 = (-gm1) * (hv0a * Pi / (-gm1)).^N;

    % gamma4 and delta (sublattice-independent)
    Hd = delta - 2 * abs(Pi).^2 * hv0a * hv4a / gm1 .* rNm1;

    % trigonal warping
    pref_tr = (N-2)*gm2/2 - (N-1)*hv0a*hv3a*abs(Pi).^2/gm1;
    H12 = H12 + pref_tr .* (hv0a * conj(Pi) / (-gm1)).^(N-3);
    H21 = H21 + pref_tr .* (hv0a * Pi / (-gm1)).^(N-3);

    sz = size(kx);
    H = complex(zeros([sz, 2, 2]));
    H(:,:,1,1) = reshape(Hd ./ rN, sz);
    H(:,:,2,2) = reshape(Hd ./ rN, sz);
    H(:,:,1,2) = reshape(H12 ./ rN, sz);
    H(:,:,2,1) = reshape(H21 ./ rN, sz);
end
