function Ug = gauge_fix_parallel_transport(U)
%GAUGE_FIX_PARALLEL_TRANSPORT  Smooth the eigenvector phases on a 2D k mesh.
%
%   Ug = rgssc.nlc.gauge_fix_parallel_transport(U) fixes the U(1) phase of each
%   band (non-degenerate bands assumed) by parallel transport, first along the
%   first mesh direction and then along the second one.
%
%   U, Ug : nb x nb_sel x Nkx x Nky

    Ug = U;
    [~, nb_sel, Nkx, Nky] = size(U);

    % along the first mesh direction
    for iy = 1:Nky
        for ix = 2:Nkx
            Uprev = squeeze(Ug(:,:,ix-1,iy));
            Ucur  = squeeze(Ug(:,:,ix,iy));
            for n = 1:nb_sel
                ov = Uprev(:,n)' * Ucur(:,n);
                ph = ov / max(abs(ov), 1e-30);
                Ucur(:,n) = Ucur(:,n) / ph;
            end
            Ug(:,:,ix,iy) = Ucur;
        end
    end

    % along the second mesh direction
    for ix = 1:Nkx
        for iy = 2:Nky
            Uprev = squeeze(Ug(:,:,ix,iy-1));
            Ucur  = squeeze(Ug(:,:,ix,iy));
            for n = 1:nb_sel
                ov = Uprev(:,n)' * Ucur(:,n);
                ph = ov / max(abs(ov), 1e-30);
                Ucur(:,n) = Ucur(:,n) / ph;
            end
            Ug(:,:,ix,iy) = Ucur;
        end
    end
end
