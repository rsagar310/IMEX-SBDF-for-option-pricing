function table10()

beta = [0.65 0.85];
model = {'merton', 'kou'};
kou = [0.1 25 2];

fprintf('%-8s  T     lambda  beta=0.65                       beta=0.85\n', '');
fprintf('%-8s                N=80        N=160       Order  N=80        N=160       Order\n', 'Model');
for m = 1:2
    for T = [0.25 1]
        for lambda = [1 5]
            p = option_problem(model{m}, 500, lambda, T, kou);
            t = graded_mesh(T, 160, 3);
            exact = exact_expm(p, t);
            fprintf('%-8s  %.2f  %6d', model{m}, T, lambda);
            for b = beta
                e80 = max_error(imex_sbdf(p, t(1:2:end), b) - exact(:,1:2:end));
                e160 = max_error(imex_sbdf(p, t, b) - exact);
                fprintf('  %.4E  %.4E  %.3f', e80, e160, log2(e80/e160));
            end
            fprintf('\n');
        end
    end
end

end
