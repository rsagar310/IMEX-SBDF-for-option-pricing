function V = cn_rannacher(p, N)

M = p.M;
in = 2:M;
I = speye(M-1);
h = p.T/N;
t = [(0:4)*h/2, (3:N)*h];
K = numel(t);

W = zeros(M+1, K);
W(:,1) = p.payoff;

for k = 2:K
    s = t(k) - t(k-1);
    v = W(:,k-1);
    if k <= 5
        theta = 1;
    else
        theta = 0.5;
    end

    rhs = v(in)/s;
    if theta < 1
        q = p.A*v(in) + source_term(p, t(k-1)) + jump_integral(p, v);
        q(1) = q(1) + p.lower*v(1);
        rhs = rhs + (1 - theta)*q;
    end

    if k == 2
        z = v;
    else
        z = 2*v - W(:,k-2);
    end
    z(1) = left_value(p, t(k));
    z(end) = 0;

    rhs = rhs + theta*source_term(p, t(k));
    rhs(1) = rhs(1) + theta*p.lower*z(1);
    B = I/s - theta*p.A;

    change = 1;
    while change > 1e-8
        y = z;
        y(in) = B\(rhs + theta*jump_integral(p, z));
        change = max(abs(y - z));
        z = y;
    end
    W(:,k) = z;
end

V = W(:,[1 3 5:K]);

end
