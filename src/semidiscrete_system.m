function [A, f1, f2] = semidiscrete_system(p)

M = p.M;
J = zeros(M-1, M+1);
for l = 1:M+1
    J(:,l) = p.g(M + l - (1:M-1)');
end
J(:,1) = J(:,1)/2;
J(:,end) = J(:,end)/2;
J = p.lambda*p.dx*J;

b = J(:,1);
b(1) = b(1) + p.lower;

A = full(p.A) + J(:,2:M);
f1 = p.tail1 + b*p.E;
f2 = p.tail2 - b*p.E*exp(p.XL);

end
