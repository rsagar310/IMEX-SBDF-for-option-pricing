function V = exact_eig(p, t)

M = p.M;
[A, f1, f2] = semidiscrete_system(p);

w1 = -(A + p.r*eye(M-1))\f1;
w2 = -A\f2;

d = sqrt(p.upper/p.lower).^(1:M-1)';
[Q, D] = eig((A.*d)./d');
mu = diag(D);
c = Q\(d.*(p.payoff(2:M) - w1 - w2));

V = zeros(M+1, numel(t));
for k = 1:numel(t)
    V(2:M,k) = real(Q*(exp(mu*t(k)).*c))./d + w1*exp(-p.r*t(k)) + w2;
end
V(1,:) = left_value(p, t(:)');

end
