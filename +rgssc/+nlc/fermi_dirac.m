function f = fermi_dirac(E, Ef, kT)
%FERMI_DIRAC  Fermi-Dirac occupation (energies in eV).
%
%   f = rgssc.nlc.fermi_dirac(E, Ef, kT). For kT <= 0 the zero-temperature
%   step function f = (E < Ef) is returned.

    if kT <= 0
        f = double(E < Ef);
    else
        f = 1 ./ (1 + exp((E - Ef)/kT));
    end
end
