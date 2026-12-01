
% Constants of the Halleys Comet

comet_a = 17.834;
comet_e = 0.96714;
comet_T = 75.32;

% Parts 2-4
cases = [0.30 0.10;
    0.30 0.50;
    0.30 0.90;
    0.30 0.967;
    0.01 0.967;
    0.01 0.99;
    0.05 0.99;
    0.10 0.99];

tol = 1e-10;
traceTol = 1e-14;
maxIt = 1000;
counts = zeros(size(cases,1),5);

for i = 1:size(cases,1)
    M = cases(i,1);
    e = cases(i,2);
    g = @(E) E-e*sin(E)-M;
    dg = @(E) 1-e*cos(E);
    phi = @(E) M+e*sin(E);

    %Calclating a reference E to a higher tolerance at each case
    [Eref,flag] = bisect(g,M-e,M+e,1e-15,maxIt);

    [~,~,F]   = fixedpoint(phi,M,traceTol,maxIt);
    [~,~,NM]  = newton(g,dg,M,traceTol,maxIt);
    [~,~,Npi] = newton(g,dg,pi,traceTol,maxIt);
    [~,~,B]   = bisect(g,M-e,M+e,traceTol,maxIt);
    [~,~,S]   = secant(g,M-e,M+e,traceTol,maxIt);

    % Part 2, measuring the change between consecutive iterations
    if i <= 5
        steps = find(abs(diff(F)) < tol,1);
        fprintf('Fixed point M=%.2f, e=%.3f, steps=%d, local factor=%.5f\n',M,e,steps,abs(e*cos(Eref)));
    end

    % Part 3, measuring error against the reference root
    histories = {NM,Npi};
    for j = 1:2
        E = histories{j};
        err = abs(E-Eref);
        Q = nan(size(err));
        k = find(err(2:end) > 5e-15 & err(1:end-1) > 0);
        Q(k) = err(k+1)./err(k).^2;

        fprintf('\nNewton M=%.2f, e=%.3f, E0=%.8f\n',M,e,E(1));
        disp(table((0:numel(E)-1)',E,err,Q,'VariableNames',{'Iteration','E','AbsError','QuadraticRatio'}))
    end

    % Part 4, counting evaluations through the first accurate estimate
    hit = @(history) find(abs(history-Eref) < tol,1);
    counts(i,:) = [hit(F)-1, hit(NM)-1, hit(Npi)-1, hit(B)+2, hit(S)-1];
end
fprintf('\nPart 4 - Function and derivative evaluation counts\n');
disp(array2table([cases,counts], 'VariableNames',{'M','e','PhiCalls','NewtonM_Each','NewtonPi_Each','Bisect_g','Secant_g'}))

% Part 5
b = comet_a*sqrt(1-comet_e^2);
Eplot = linspace(0,2*pi,1000);
[xYear,yYear] = arrayfun(@halley,0:floor(comet_T));

figure
plot(comet_a*(cos(Eplot)-comet_e),b*sin(Eplot))
hold on
plot(xYear,yYear,'o')
axis equal
grid on
xlabel('x (AU)')
ylabel('y (AU)')
legend('Orbit','Yearly positions')

ellipseError = max(abs(((xYear+comet_a*comet_e)/comet_a).^2 + (yYear/b).^2-1));
fprintf('\nPart 5 - Orbit verification\n');
fprintf('Maximum ellipse equation error = %.3e\n',ellipseError)

epoch = datetime(1986,2,9);
as_of = datetime('today');
days_per_year = 365.25;
t_today = days(as_of-epoch)/days_per_year;

[~,~,rPeri,vPeri]   = halley(0);
[~,~,rAph,vAph]     = halley(comet_T/2);
[~,~,rToday,vToday] = halley(t_today);

fprintf('\nPart 5(a) - Distance from the Sun and speed\n');
fprintf('Perihelion  r = %.8f AU, v = %.8f km/s\n',rPeri,vPeri)
fprintf('Aphelion    r = %.8f AU, v = %.8f km/s\n',rAph,vAph)
fprintf('Today       r = %.8f AU, v = %.8f km/s\n',rToday,vToday)

next_peri = comet_T*(floor(t_today/comet_T)+1);
next_aph = comet_T/2 + comet_T*(floor((t_today-comet_T/2)/comet_T)+1);
passages = epoch+days(days_per_year*[next_peri,next_aph]);
passages.Format = 'yyyy-MM-dd';
fprintf('\nPart 5(b) - Next passage dates\n');
fprintf('Next perihelion %s\nNext aphelion %s\n',char(passages(1)),char(passages(2)))

%Part 6

fprintf('\nPart 6 - Neptune and 1 AU crossings\n');
neptune_distance = 30.07;
g = @(t) halleyDistance(t) - neptune_distance;
neptune_outbound = secant(g,10,30,tol,maxIt);
neptune_inbound = secant(g,50,70,tol,maxIt);
fprintf('outbound = %.12f, inbound = %.12f\n', neptune_outbound, neptune_inbound);

g = @(t) halleyDistance(t) - 1;
outbound = secant(g,0,1, tol,maxIt);
inbound = secant(g,75,comet_T, tol,maxIt);
fprintf('AU increase past 1 at %.12f, AU decrease below 1 at %.12f\n', outbound, inbound);
days_within_1AU = days_per_year*(outbound+comet_T-inbound);
fprintf('Time within 1 AU = %.8f days\n',days_within_1AU)

neptune_dates = epoch+days(days_per_year*[neptune_outbound,neptune_inbound]);
neptune_dates.Format = 'yyyy-MM-dd';
fprintf('Neptune outbound %s, inbound %s\n',char(neptune_dates(1)),char(neptune_dates(2)))

R = [neptune_distance,1];
Eout = acos((1-R/comet_a)/comet_e);
t_out_exact = comet_T/(2*pi)*(Eout-comet_e*sin(Eout));
t_in_exact = comet_T-t_out_exact;

fprintf('Neptune max time error = %.3e yr\n',max(abs([neptune_outbound-t_out_exact(1),neptune_inbound-t_in_exact(1)])))
fprintf('1 AU max time error = %.3e yr\n',max(abs([outbound-t_out_exact(2),inbound-t_in_exact(2)])))

%Part 7
mean_motion = sqrt(4*pi^2/1.28^3);

fprintf('\nPart 7 - Hyperbolic Kepler equation\n');
for M = [0.5, 1, 2, 5, 10]
    [~,~,r,~,H,n] = mua(M/mean_motion);
    fprintf('M=%4.1f  H=%.10f  r=%.8f AU  updates=%d\n',M,H,r,n)
end

t = linspace(-3,3,301);
[~,~,rPlot] = arrayfun(@mua,t);
figure
plot(t,rPlot)
grid on
xlabel('Years from perihelion')
ylabel('Distance from Sun (AU)')

% Part 8b

fprintf('\nPart 8b - Another body\n');

%I'm doing the astroid Icarus
icarus_a = 1.078;
icarus_e = 0.8269;
icarus_b = icarus_a*sqrt(1-icarus_e^2);
icarus_T = 1.12;
%[xYear,yYear] = arrayfun(@icarus,0:0.1:floor(icarus_T));

figure;
hold on
axis equal
grid on
xlabel('x (AU)')
ylabel('y (AU)')
plot(icarus_a*(cos(Eplot)-icarus_e),icarus_b*sin(Eplot), color = "black")
plot(0,0,'o', color = '#FFAA00');
plot(0.387*cos(Eplot),0.387*sin(Eplot), color = "#828282")
plot(0.723*cos(Eplot),0.723*sin(Eplot), color = "#FFC57D")
plot(cos(Eplot),sin(Eplot), color = "b")
plot(1.524*cos(Eplot),1.524*sin(Eplot), color = "r")
%plot(xYear,yYear,'o')
legend('Icarus','Sun','Mercury','Venus','Earth','Mars')
hold off

g = @(t) icarusDistance(t) - 1;
outbound = secant(g,0,0.5, tol,maxIt);
inbound = secant(g,0.5,icarus_T, tol,maxIt);
fprintf('AU increase past 1 at %.12f, AU decrease below 1 at %.12f\n', outbound, inbound);
days_within_1AU = days_per_year*(outbound+icarus_T-inbound);
fprintf('Time within 1 AU = %.8f days\n',days_within_1AU)

