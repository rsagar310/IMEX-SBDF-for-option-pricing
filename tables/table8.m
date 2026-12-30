function table8()

p = option_problem('merton', 500);
beta = [0.6 0.75 1];
N = [40 80 160 320];
file = fullfile(fileparts(mfilename('fullpath')), '..', 'data', 'mesh_factors.mat');
data = load(file);

E = zeros(numel(N), numel(beta));
pos = 0;
for j = 1:numel(beta)
    for i = 1:numel(N)
        for q = 1:20
            c = data.factors(pos + (1:N(i)));
            pos = pos + N(i);
            t = random_mesh(p.T, N(i), c(:)');
            D = imex_sbdf(p, t, beta(j)) - exact_eig(p, t);
            E(i,j) = max(E(i,j), max_error(D));
        end
    end
end

fprintf('     N  beta=0.6    Order  beta=0.75   Order  beta=1      Order\n');
print_rows(N, E);

end

function t = random_mesh(T, N, c)

s = diff(((0:N)/N).^3).*4.8.^c;
for k = 3:N
    s(k) = min(s(k), 4.85*s(k-1));
end
t = [0 cumsum(s)];
t = T*t/t(end);

end
