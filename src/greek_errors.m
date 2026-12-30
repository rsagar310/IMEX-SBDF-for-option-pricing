function greek_errors(name)

beta = [0.5 0.6 0.65 0.75 1];
gamma = [1 3];
M = [1600 3200];
N = [20 10];
E = zeros(2, 2, numel(beta));

for i = 1:2
    p = option_problem('merton', M(i));
    V = imex_sbdf(p, graded_mesh(p.T, 4000, 3), 1);
    ref = greeks(p, V(:,end), name);
    for k = 1:2
        for j = 1:numel(beta)
            V = imex_sbdf(p, graded_mesh(p.T, N(i), gamma(k)), beta(j));
            E(k,i,j) = max(abs(greeks(p, V(:,end), name) - ref));
        end
    end
end

fprintf(' gamma     M    N  beta=0.5    beta=0.6    beta=0.65   beta=0.75   beta=1\n');
for k = 1:2
    for i = 1:2
        fprintf('%6d %5d %4d', gamma(k), M(i), N(i));
        fprintf('  %.4E', E(k,i,:));
        fprintf('\n');
    end
end

end
