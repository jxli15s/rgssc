function rH = hermitianize_rmn(r_mn)
%HERMITIANIZE_RMN  Hermitian projection of the interband Berry connection.
%
%   rH = rgssc.nlc.hermitianize_rmn(r_mn) returns 0.5*(r + r^dagger), where the
%   dagger conjugates and swaps the band indices (m,n) = dimensions 3 and 4 of
%   r_mn (size Nkx x Nky x nb x nb x 2).

    rH = 0.5 * (r_mn + permute(conj(r_mn), [1 2 4 3 5]));
end
