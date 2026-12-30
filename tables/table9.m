function table9()

p = option_problem('merton', 500);
ratio = [3 4.8 8 12 16];
exact = exact_eig(p, p.T);

fprintf('   N  beta  r=3      r=4.8    r=8      r=12     r=16\n');
for N = [24 48]
    for beta = [0.5 0.6 0.75 1]
        fprintf('%4d  %.2f', N, beta);
        for r = ratio
            s = r.^(0:N-1);
            t = p.T*[0 cumsum(s)]/sum(s);
            V = imex_sbdf(p, t, beta);
            fprintf('  %.1E', final_error(V(:,end) - exact));
        end
        fprintf('\n');
    end
end

end
