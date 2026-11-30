function [p,flag,history] = newton(fun,Dfun,p0,tol,maxIt)

n = 0; flag = 1; history = p0; % Initializaiton


while n <= maxIt
   p = p0 - fun(p0)/Dfun(p0); 
   history(end+1,1) = p;
   if abs(p-p0) < tol
        flag = 0; break; 
   else
       n = n+1; 
       p0 = p;
   end
end


    