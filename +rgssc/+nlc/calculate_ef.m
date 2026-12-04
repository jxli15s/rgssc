function efermi = calculate_ef(Enk, u)
%CALCULATE_EF  Fermi level for a given filling fraction.
%
%   efermi = rgssc.nlc.calculate_ef(Enk, u) takes the lowest ceil(numel(Enk)*u)
%   eigenvalues among all entries of Enk and returns the largest of them.
%   u = 0.5 gives charge neutrality for a particle-hole balanced set of bands.

    arguments
        Enk {mustBeNumeric}
        u (1,1) double {mustBeGreaterThanOrEqual(u,0), mustBeLessThanOrEqual(u,1)}
    end

    total_states = numel(Enk);
    occupied_states = ceil(total_states * u);
    efermi = max(mink(Enk(:), occupied_states));
end
