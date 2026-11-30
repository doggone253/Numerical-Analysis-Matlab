function [p,flag,history] = secant(fun,p0,p1,tol,maxIt)
f0 = fun(p0);
f1 = fun(p1);
p = p1;
flag = 1;
history = [p0; p1];

if f0 == 0
    p = p0;
    history = p0;
    flag = 0;
    return
end

for n = 1:maxIt
    if f1 == 0
        flag = 0;
        return
    end

    denom = f1-f0;
    if denom == 0 || ~isfinite(denom)
        return
    end

    p = p1-f1*(p1-p0)/denom;
    history(end+1,1) = p;

    if abs(p-p1) < tol
        flag = 0;
        return
    end

    p0 = p1;
    f0 = f1;
    p1 = p;
    f1 = fun(p1);
end
end