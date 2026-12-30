function V = exact_expm(p, t)

M = p.M;
[A, f1, f2] = semidiscrete_system(p);
B = [A, f1, f2; zeros(1,M-1), -p.r, 0; zeros(1,M+1)];

w = [p.payoff(2:M); 1; 1];
V = zeros(M+1, numel(t));
V(:,1) = p.payoff;
for n = 2:numel(t)
    w = expm(B*(t(n) - t(n-1)))*w;
    V(2:M,n) = w(1:M-1);
end
V(1,:) = left_value(p, t(:)');

end
