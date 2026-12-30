function time_convergence(model)

p = option_problem(model, 500);
beta = [0.5 0.75 1];
N = [40 80 160 320 640];
Nref = 2560;

for gamma = [1 3]
    E = zeros(numel(N), numel(beta));
    for j = 1:numel(beta)
        Vref = imex_sbdf(p, graded_mesh(p.T, Nref, gamma), beta(j));
        for i = 1:numel(N)
            V = imex_sbdf(p, graded_mesh(p.T, N(i), gamma), beta(j));
            E(i,j) = max_error(V - Vref(:,1:Nref/N(i):end));
        end
    end
    fprintf('gamma = %d\n', gamma);
    fprintf('     N  beta=0.5    Order  beta=0.75   Order  beta=1      Order\n');
    print_rows(N, E);
end

end
