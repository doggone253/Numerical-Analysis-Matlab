
% Constants of the Halleys Comet

comet_a = 17.834;
comet_e = 0.96714;
comet_T = 75.32;

%2

%fixed point
M = 0.3;
tol = 10^(-10);
for e = [0.1 0.5 0.9 0.967]
g = @(E) M + e*(sin(E));
fixedpoint(g,M,tol,1000);
end

M = 0.01;
e = 0.967;
g = @(E) M + e*(sin(E));
fixedpoint(g,M,tol,1000);

%3

%newton

%This is the exact e for use in calculating error
M = 3;
g = @(E) E - e*(sin(E)) - M;
dg = @(E) 1 - e*(cos(E));
exact_E = newton(g,dg,M,10^(-300),10000000);
exact_E;


M = 3;
for e = [0.1 0.5 0.9 0.967]
g = @(E) E - e*(sin(E)) - M;
dg = @(E) 1 - e*(cos(E));
%newton(g,dg,M,tol,1000)
abs(exact_E - newton(g,dg,M,tol,1000))
end

for e = [0.1 0.5 0.9 0.967]
g = @(E) E - e*(sin(E)) - M;
dg = @(E) 1 - e*(cos(E));
%newton(g,dg,pi,tol,1000)
abs(exact_E - newton(g,dg,pi,tol,1000))
end

M = 0.01;
e = 0.967;
g = @(E) E - e*(sin(E)) - M;
dg = @(E) 1 - e*(cos(E));
newton(g,dg,M,tol,1000);

M = 0.01;
e = 0.967;
g = @(E) E - e*(sin(E)) - M;
dg = @(E) 1 - e*(cos(E));
newton(g,dg,pi,tol,1000);

%4

%bisection method
M = 3;
tol = 10^(-10);
for e = [0.1 0.5 0.9 0.967]
g = @(E) E - e*(sin(E)) - M;
bisect(g, M - e, M + e,tol,1000);
end

M = 0.01;
e = 0.967;
g = @(E) E - e*(sin(E)) - M;
bisect(g, M - e, M + e,tol,1000);

%secant method
M = 3;
tol = 10^(-10);
for e = [0.1 0.5 0.9 0.967]
g = @(E) E - e*(sin(E)) - M;
secant(g, M - e, M + e,tol,1000);
end

M = 0.01;
e = 0.967;
g = @(E) E - e*(sin(E)) - M;
secant(g, M - e, M + e,tol,1000);

%5

figure; 
hold on
for t = 0:75
    [x, y, ~, ~] = halley(t);
    plot(x, y, 'o')
end
hold off
%did NOT expect that to work lol looks awesome lowkey

%5a
[x,y,r,v] = halley(0);
fprintf('distance: %.12f  velocity: %.12f\n',[r,v])

halley(comet_T/2);
fprintf('distance: %.12f  velocity: %.12f\n',[r,v])

halley(40.8301);
fprintf('distance: %.12f  velocity: %.12f\n',[r,v])

%6

neptune_distance = 30.07;
g = @(t) halleyDistance(t) - neptune_distance;
neptune_outbound = secant(g,10,30,tol,1000);
neptune_inbound = secant(g,50,70,tol,1000);
fprintf('outbound = %.12f, inbound = %.12f\n', neptune_outbound, neptune_inbound);

g = @(t) halleyDistance(t) - 1;
outbound = secant(g,0,1, tol,1000);
inbound = secant(g,75,75.1, tol,1000);
fprintf('AU increase past 1 at %.12f, AU decrease below 1 at %.12f\n', outbound, inbound);
days_within_1AU = 365.25 * comet_T * (1 - (inbound-outbound)/comet_T);

%7

e = 1.2;
a = 1.28;
for M = [0.5, 1, 2, 5, 10]
g = @(H) H - sinh(H) + M;
dg = @(H) 1 - cosh(H);
H0 = asinh(M/e);
r = a * (e * newton(g,dg,H0,tol,1000) - 1 );
end

figure; 
hold on
for t = -3:3
    [~, ~, r, ~] = mua(t);
    plot(t, r, 'o')
end
hold off