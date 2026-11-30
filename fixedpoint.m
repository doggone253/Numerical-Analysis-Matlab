function [p,flag,history] = fixedpoint(fun,p0,tol,maxIt)

n = 1; flag = 1; history = p0; % Initialization


while n < maxIt
    p = fun(p0);
    history(end+1,1) = p;
    if abs(p-p0) < tol
        flag = 0; % flag down, the result is reliable 
        break;
    else
        n = n+1;
        p0 = p;
    end
end

