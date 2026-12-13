function plot_calibration(out)
label=sprintf('%s / %s     %.4f keV     distance %.3f mm',out.cfg.detector,out.cfg.reference,out.input.energy_keV,out.params(3));
figure('Name',label,'NumberTitle','off','Color','w','Position',[65 70 1110 755]);
blue=[.02 .31 .54]; red=[.83 .28 .07];
if strcmp(out.mode,'intensity')
    f=out.fit;
    subplot(2,1,1)
    plot(f.q,f.measured.*f.totalCorr,'.','Color',blue); hold on
    plot(f.q,f.model.*f.totalCorr,'.','Color',red);
    legend('Measured','Prediction'); ylabel('Corrected intensity'); title(label,'Interpreter','none');
    subplot(2,1,2)
    scatter(f.q,(f.measured-f.model).*f.totalCorr,5,f.module,'filled');
    ylabel('Corrected residual'); colorbar
else
    r=out.rings;
    used=r.counts>=10;
    if ~isempty(out.TP) && any(isfinite(out.profile.mean) & out.profile.mean>0)
        q=out.profile.qCenters(:); y=out.profile.mean(:);
        ok=isfinite(y) & y>0 & out.profile.counts(:)>0;
        y(~ok)=NaN;
        limits=[min(q(ok)) max(q(ok))];
        subplot(3,1,1)
        plot(q,log10(y),'Color',blue,'LineWidth',1.1); hold on
        yb=ylim; h=diff(yb);
        sticks=r.q(r.q>=limits(1) & r.q<=limits(2)).';
        plot([sticks;sticks],repmat(yb(2)+[.01;.09]*h,1,numel(sticks)),'Color',red,'LineWidth',1.3);
        ylim([yb(1) yb(2)+.12*h]); xlim(limits);
        ylabel('log10 intensity'); title([label '     |     orange ticks = reference'],'Interpreter','none');
        subplot(3,1,2)
        z=out.TP.mean.'; phi=out.TP.phiCenters(:)*180/pi;
        ok=isfinite(z) & z>0;
        rows=any(ok,2);
        z(~ok)=NaN; z=log10(z);
        vals=sort(z(ok));
        low=vals(1+round(.05*(numel(vals)-1))); high=vals(1+round(.995*(numel(vals)-1)));
        z(~ok)=low-1;
        imagesc(q,phi,z); axis xy
        colormap([.89 .91 .93;viridis_local(128)]);
        if high>low, caxis([low-(high-low)/127 high]); end
        ylim([max(-180,min(phi(rows))-1) min(180,max(phi(rows))+1)]); xlim(limits)
        ylabel('Azimuth (deg)'); title('Corrected intensity vs azimuth   |   log scale, gray = no positive signal');
        subplot(3,1,3)
    else
        limits=[min(r.q) max(r.q)];
    end
    plot(limits,[0 0],'-','Color',[.5 .5 .5]); hold on
    x=r.q(used);
    plot([x x].',[r.p16(used) r.p84(used)].','Color',blue,'LineWidth',1.5);
    plot(x,r.medianDQ(used),'o','MarkerSize',4,'Color',red,'MarkerFaceColor',red);
    xlim(limits); ylabel('q - reference (1/A)');
    title(sprintf('Median and 16-84%% (10+ pixels)    |    %d assigned, %d rejected    |    RMS (weighted) %.5f 1/A',r.assigned,r.rejected,out.validation.wrms_Ainv))
end
xlabel('q (inverse Angstrom)');
end

function m=viridis_local(n)
m=interp1(linspace(0,1,5),[.08 .11 .27;.11 .30 .48;.06 .52 .57;.39 .76 .60;.99 .87 .29],linspace(0,1,n));
end
