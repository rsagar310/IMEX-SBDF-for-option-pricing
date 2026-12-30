function table7()

p = option_problem('merton', 1024);
N = [80 320];
method = {'IMEX-CNAB, uniform steps', 'IMEX-BDF2, uniform steps', ...
          'Crank-Nicolson, Rannacher', 'IMEX-BDF2, gamma=3', ...
          'Proposed, beta=0.75, gamma=3', 'Proposed, beta=0.6, gamma=3', ...
          'Proposed, beta=0.5, gamma=3'};
beta = [0.5 1 0 1 0.75 0.6 0.5];
gamma = [1 1 1 3 3 3 3];

fprintf('%-30s  max error               error at t=T\n', '');
fprintf('%-30s  N=80        N=320       N=80        N=320\n', 'Method');
for i = 1:7
    e = zeros(2,2);
    for j = 1:2
        t = graded_mesh(p.T, N(j), gamma(i));
        if i == 3
            V = cn_rannacher(p, N(j));
        else
            V = imex_sbdf(p, t, beta(i));
        end
        D = V - exact_eig(p, t);
        e(j,1) = max_error(D);
        e(j,2) = final_error(D);
    end
    fprintf('%-30s  %.4E  %.4E  %.4E  %.4E\n', method{i}, e);
end

end
