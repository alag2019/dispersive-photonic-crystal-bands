% LiTaO3-like polaritonic rods and Drude rods in air, square lattice.
clear; close all; figure('Color','w','Position',[100 100 900 400]);
p = struct('lattice','square','r',0.25,'eps_bg',1,'model','polar','einf',13.4,'wT',0.6,'wL',1.05,'N',5);
[w,x,t] = bands_dispersive(p); subplot(1,2,1); plot(x,w,'b.','MarkerSize',5); hold on; yline(p.wT,'r--'); ylim([0 1]); deco(t,'polaritonic rods, dashed: \omega_T');
p = struct('lattice','square','r',0.2,'eps_bg',1,'model','drude','wp',1,'N',7);
[w,x,t] = bands_dispersive(p); subplot(1,2,2); plot(x,w(1:8,:),'b','LineWidth',1.3); ylim([0 1.2]); deco(t,'Drude rods, \omega_p = 1');
fprintf('metal rods: no band below the cutoff frequency %.4f\n',min(w(1,:))); saveas(gcf,'example.png');
function deco(t,s)
set(gca,'XTick',t,'XTickLabel',{'\Gamma','X','M','\Gamma'}); xlim(t([1 end])); grid on; ylabel('\omega a/2\pic'); title(s);
end
