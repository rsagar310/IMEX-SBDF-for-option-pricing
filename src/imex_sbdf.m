function V = imex_sbdf(p, t, beta)

M = p.M;
N = numel(t) - 1;
in = 2:M;
I = speye(M-1);

V = zeros(M+1, N+1);
v0 = p.payoff;
V(:,1) = v0;

s = t(2) - t(1);
v1 = zeros(M+1, 1);
v1(1) = left_value(p, t(2));
rhs = v0(in)/s + jump_integral(p, v0) + source_term(p, t(2));
rhs(1) = rhs(1) + p.lower*v1(1);
v1(in) = (I/s - p.A)\rhs;
V(:,2) = v1;

for n = 3:N+1
    s = t(n) - t(n-1);
    r = s/(t(n-1) - t(n-2));

    a2 = (1 + 2*beta*r)/(1 + r);
    a1 = r - 1 - 2*beta*r;
    a0 = r^2*(2*beta - 1)/(1 + r);

    v = zeros(M+1, 1);
    v(1) = left_value(p, t(n));

    rhs = -(a1*v1(in) + a0*v0(in))/s;
    rhs = rhs + jump_integral(p, (1 + beta*r)*v1 - beta*r*v0);
    rhs = rhs + (1 - beta)*(p.A*v1(in) + source_term(p, t(n-1)));
    rhs = rhs + beta*source_term(p, t(n));
    rhs(1) = rhs(1) + p.lower*((1 - beta)*v1(1) + beta*v(1));
    v(in) = ((a2/s)*I - beta*p.A)\rhs;

    V(:,n) = v;
    v0 = v1;
    v1 = v;
end

end
