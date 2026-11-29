function [x, y, r, v] = halley(t)

a = 17.834;
e = 0.96714;
T = 75.32;


M = ((2*pi)/T) * t;
%whatever method we pick to solve E

x = a*(cos(E) - e);
y = (a*(1 - e^2)^(1/2))*sin(E);
r = a*(1 - e*cos(E));
v = 2*atan( sqrt( (1+e)/(1-e) ) * tan(E/2) );
