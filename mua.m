function [x,y,r,v,H,n] = mua(t)
e = 1.2;
a = 1.28;
M = sqrt(4*pi^2/a^3)*t;

g = @(H) e*sinh(H)-H-M;
dg = @(H) e*cosh(H)-1;
[H,flag,history] = newton(g,dg,asinh(M/e),1e-10,1000);
assert(flag == 0,'Hyperbolic Kepler solve failed.')
n = numel(history)-1;

x = a*(e-cosh(H));
y = a*sqrt(e^2-1)*sinh(H);
r = a*(e*cosh(H)-1);
v = 4.740*sqrt(4*pi^2*(2/r+1/a));
end