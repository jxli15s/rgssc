function swm = swm_parameters(N)
%SWM_PARAMETERS  Slonczewski-Weiss-McClure-type parameters of N-layer rhombohedral graphene.
%
%   swm = rgssc.swm_parameters(N) returns a struct with fields
%   gamma0, gamma1, gamma2, gamma3, gamma4, delta (all in meV) and N.
%
%   The N = 5 values (gamma0 = 3160, gamma1 = 435, gamma2 = -18.5,
%   gamma3 = -322, gamma4 = -67.5, delta = -0.147 meV) were extracted from
%   first-principles calculations of rhombohedral pentalayer graphene and are
%   the ones used in the paper (Extended Data Table 1 / Methods).

    arguments
        N (1,1) double {mustBeInteger, mustBeInRange(N, 2, 6)} = 5
    end

    switch N
        case 2
            p = [3160, 500,   0.0, -280, -200,  -0.05];
        case 3
            p = [3160, 460, -17.0, -300,  -86,  -1.1];
        case 4
            p = [3160, 445, -18.2, -319,  -79,  -0.066];
        case 5
            p = [3160, 435, -18.5, -322, -67.5, -0.147];
        case 6
            p = [3160, 430, -18.5, -325,  -73,  -1.6];
    end

    swm = struct('N', N, 'gamma0', p(1), 'gamma1', p(2), 'gamma2', p(3), ...
        'gamma3', p(4), 'gamma4', p(5), 'delta', p(6));
end
