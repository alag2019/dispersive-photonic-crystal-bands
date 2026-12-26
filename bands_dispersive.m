function [w,kx,ticks] = bands_dispersive(p)
%BANDS_DISPERSIVE  2D photonic crystal of polaritonic or metallic (Drude) rods.
%   E parallel to the rods. The frequency-dependent permittivity turns the
%   plane-wave problem into a polynomial eigenvalue problem in w^2:
%     'polar': eps = einf*(wL^2-w^2)/(wT^2-w^2)     'drude': eps = 1 - wp^2/w^2
%   p.lattice 'square'|'hex', p.r radius/a (Inf fills all space), p.eps_bg
%   p.model, p.einf, p.wT, p.wL  or  p.wp   (all frequencies in units 2*pi*c/a)
%   p.N plane waves -N..N (5), p.nk points per edge (8), p.k optional k list (2*pi/a)
%   w  all eigenfrequencies, ascending, one column per k. In the polar model many
%      nearly flat phonon-like branches pile up just below and at wT.
d = struct('N',5,'nk',8,'k',[]); for f = fieldnames(d)', if ~isfield(p,f{1}), p.(f{1}) = d.(f{1}); end, end
if strcmpi(p.lattice,'square'), b1 = [1 0]; b2 = [0 1]; Ac = 1; c = [0 0; 0.5 0; 0.5 0.5; 0 0];
else, b1 = [1 -1/sqrt(3)]; b2 = [0 2/sqrt(3)]; Ac = sqrt(3)/2; c = [0 0; 0 1/sqrt(3); 1/3 1/sqrt(3); 0 0]; end
[m,n] = meshgrid(-p.N:p.N); G = m(:)*b1+n(:)*b2; ng = size(G,1); I = eye(ng);
if isinf(p.r), F = I; else
    x = 2*pi*p.r*hypot(G(:,1)-G(:,1).',G(:,2)-G(:,2).'); F = ones(ng); q = x > 1e-9; F(q) = 2*besselj(1,x(q))./x(q); F = pi*p.r^2/Ac*F;
end
k = p.k; ticks = [];
if isempty(k)
    k = c(1,:); ticks = 0;
    for i = 1:3, k = [k; c(i,:)+(1:p.nk)'/p.nk*(c(i+1,:)-c(i,:))]; ticks(end+1) = ticks(end)+norm(c(i+1,:)-c(i,:)); end %#ok<AGROW>
end
kx = [0; cumsum(hypot(diff(k(:,1)),diff(k(:,2))))]; w = [];
for i = 1:size(k,1)
    K = diag(sum((k(i,:)+G).^2,2));
    switch lower(p.model)
        case 'polar'
            B = p.eps_bg*(I-F)+p.einf*F; A0 = p.wT^2*K; A1 = -K-p.wT^2*B-p.einf*(p.wL^2-p.wT^2)*F;
            % companion form; B is positive definite
            x = eig([zeros(ng) I; -(B\A0) -(B\A1)]);
        case 'drude'
            B = p.eps_bg*(I-F)+F; x = eig(K+p.wp^2*F,(B+B')/2);
        otherwise, error('model must be polar or drude');
    end
    w(:,i) = sort(sqrt(max(real(x),0))); %#ok<AGROW>
end
end
