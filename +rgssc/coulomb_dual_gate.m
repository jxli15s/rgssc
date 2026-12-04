function C = coulomb_dual_gate(mesh, N, epsilon, d_gate_cm, d_layer_cm, ke)
%COULOMB_DUAL_GATE  Dual-gate-screened Coulomb interaction between the outer layers.
%
%   C = rgssc.coulomb_dual_gate(mesh, N, epsilon, d_gate_cm, d_layer_cm, ke)
%
%   Same-layer (s) and different-layer (d) interactions between the two
%   outermost layers of an N-layer stack midway between two metallic gates,
%
%     V_s(q) = (2 pi e^2/(epsilon q)) [cosh(2 q d_gate) - cosh((N-1) q d)] / sinh(2 q d_gate),
%     V_d(q) = (2 pi e^2/(epsilon q)) [cosh((2 d_gate - (N-1) d) q) - 1]  / sinh(2 q d_gate),
%
%   with d_gate the distance from the mid-plane to each gate and d the
%   interlayer distance. Units: meV and cm (ke = e^2/(4 pi eps0) = 1.44e-4 meV cm).
%
%   Fields of C:
%     V_r  : nk x nk x 8 x 8 Fourier transform (fft2) of V(q) on the mesh,
%            arranged as kron(ones(4), [[V_s, V_d]; [V_d, V_s]]) in the
%            spin x valley x sublattice basis; used for the Fock convolution
%     V_s0, V_d0 : finite q -> 0 limits of V_s and V_d (meV cm^2), used for
%            the Hartree term
%     C_VI : constant used for the valley-interchange term (meV cm^2)

    arguments
        mesh struct
        N (1,1) double = 5
        epsilon (1,1) double = 27
        d_gate_cm (1,1) double = 36.9e-7
        d_layer_cm (1,1) double = 3.35e-8
        ke (1,1) double = 1.44e-4
    end

    q = sqrt(mesh.kx.^2 + mesh.ky.^2) ./ mesh.a_lat_cm + 1e-15;   % cm^-1
    d_gate = d_gate_cm;
    d_lay = d_layer_cm;

    kernel_S = (1 ./ q) .* (cosh(2*q*d_gate) - cosh(q*(N-1)*d_lay)) ./ sinh(2*q*d_gate);
    kernel_D = (1 ./ q) .* (cosh(2*q*d_gate - q*(N-1)*d_lay) - 1) ./ sinh(2*q*d_gate);

    V_S_r = 2*pi*ke/epsilon * fft2(kernel_S);
    V_D_r = 2*pi*ke/epsilon * fft2(kernel_D);

    nk = size(mesh.kx, 1);
    V_r = zeros(nk, nk, 8, 8);
    V_orb = zeros(nk, nk, 2, 2);
    V_orb(:,:,1,1) = V_S_r;
    V_orb(:,:,2,2) = V_S_r;
    V_orb(:,:,1,2) = V_D_r;
    V_orb(:,:,2,1) = V_D_r;
    for f1 = 0:3
        for f2 = 0:3
            for o1 = 1:2
                for o2 = 1:2
                    V_r(:,:,f1*2+o1,f2*2+o2) = V_orb(:,:,o1,o2);
                end
            end
        end
    end

    C = struct();
    C.V_r = V_r;
    C.V_d0 = 2*pi*ke/epsilon * (d_gate - (N-1)*d_lay + ((N-1)*d_lay)^2/(4*d_gate));
    C.V_s0 = 2*pi*ke/epsilon * (d_gate - ((N-1)*d_lay)^2/(4*d_gate));
    C.C_VI = 2*pi*ke/epsilon * (d_gate - ((N-1)*d_lay)^2/(4*d_gate));
    C.epsilon = epsilon;
    C.d_gate_cm = d_gate;
    C.d_layer_cm = d_lay;
    C.ke = ke;
end
