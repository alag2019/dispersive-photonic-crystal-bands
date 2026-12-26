k = [0.3 0.1]; k2 = sum(k.^2);
% 1) uniform polar crystal: exact phonon-polariton branches
p = struct('lattice','square','r',Inf,'eps_bg',1,'model','polar','einf',4,'wT',0.5,'wL',0.8,'N',1,'k',k);
w = bands_dispersive(p); b = k2+p.einf*p.wL^2; ex = sqrt((b+[-1 1]*sqrt(b^2-4*p.einf*k2*p.wT^2))/(2*p.einf));
for e = ex, assert(min(abs(w-e)) < 1e-9,'polariton branch'); end
% 2) uniform plasma: w^2 = wp^2 + k^2
p = struct('lattice','hex','r',Inf,'eps_bg',1,'model','drude','wp',0.7,'N',1,'k',k); w = bands_dispersive(p);
assert(abs(w(1)-sqrt(0.49+k2)) < 1e-10,'plasma');
% 3) wL = wT removes the dispersion: static rods eps = einf, plus flat states at wT
p = struct('lattice','square','r',0.2,'eps_bg',1,'model','polar','einf',9,'wT',2,'wL',2,'N',4,'k',k); w = bands_dispersive(p);
[m,n] = meshgrid(-4:4); G = [m(:) n(:)]; x = 2*pi*0.2*hypot(G(:,1)-G(:,1).',G(:,2)-G(:,2).'); F = ones(81); F(x > 0) = 2*besselj(1,x(x > 0))./x(x > 0);
s = sqrt(sort(eig(diag(sum((k+G).^2,2)),eye(81)+8*pi*0.04*F))); assert(max(abs(w(1:5)-s(1:5))) < 1e-7,'static limit');
% 4) every polar mode satisfies the self-consistent static problem at its own eps(w)
p.wT = 0.6; p.wL = 0.9; w = bands_dispersive(p); w1 = w(1); e = 9*(0.81-w1^2)/(0.36-w1^2);
s = sqrt(sort(eig(diag(sum((k+G).^2,2)),eye(81)+(e-1)*pi*0.04*F))); assert(abs(s(1)-w1) < 1e-8,'self consistency');
disp('PASS dispersive-photonic-crystal-bands');
