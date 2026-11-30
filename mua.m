function [x, y, r, v] = mua(t)

e = 1.2;
a = 1.28;

M = sqrt( (4*pi^2)/(a^3) ) * t;
g = @(H) H - sinh(H) + M;
dg = @(H) 1 - cosh(H);
H0 = asinh(M/e);
H = newton(g,dg,H0,10^(-10),1000);

x = a*(cos(H) - e);
y = (a*(1 - e^2)^(1/2))*sin(H);
r = a * (e * cosh(H) - 1 );
v = (sqrt( 4 * pi^2 * ((2/r) - (1/a)))) * 4.740;