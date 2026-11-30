function [x, y, r, v] = halley(t)

a = 17.834;
e = 0.96714;
T = 75.32;

M = ((2*pi)/T) * t;
%We can change it from newton if something else works better, i'm just
%kinda running through it all surface level, can change stuff later
g = @(E) E - e*(sin(E)) - M;
dg = @(E) 1 - e*(cos(E));
E = newton(g,dg,M,10^(-10),10000);

x = a*(cos(E) - e);
y = (a*(1 - e^2)^(1/2))*sin(E);
r = a*(1 - e*cos(E));
v = (sqrt( 4 * pi^2 * ((2/r) - (1/a)))) * 4.740;
