function table2()

ref = [9.285418 3.149026 1.401186];
S = [90 100 110];

for beta = [0.5 0.75 1]
    E = zeros(5,3);
    M = zeros(5,1);
    for q = 1:5
        M(q) = 128*2^(q-1);
        N = 25*2^(q-1);
        p = option_problem('merton', M(q));
        V = imex_sbdf(p, graded_mesh(p.T, N, 3), beta);
        E(q,:) = abs(interp1(p.E*exp(p.x), V(:,end), S, 'spline') - ref);
    end
    fprintf('beta = %.2f\n', beta);
    fprintf('     M  S=90        Order  S=100       Order  S=110       Order\n');
    print_rows(M, E);
end

end
