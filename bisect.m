function [p,flag,history] = bisect(fun,a,b,tol,maxIt)
fa = fun(a);
fb = fun(b);
flag = 1;
history = zeros(0,1);
p = (a+b)/2;

if fa == 0
    p = a;
    history = p;
    flag = 0;
    return
elseif fb == 0
    p = b;
    history = p;
    flag = 0;
    return
elseif sign(fa) == sign(fb)
    error('The endpoints must bracket a root.')
end

for n = 1:maxIt
    p = (a+b)/2;
    fp = fun(p);
    history(end+1,1) = p;

    if fp == 0 || (b-a)/2 < tol
        flag = 0;
        return
    end

    if sign(fp) == sign(fa)
        a = p;
        fa = fp;
    else
        b = p;
    end
end
end