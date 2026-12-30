function p = option_problem(model, M, lambda, T, kou)

if nargin < 3
    lambda = 0.1;
end
if nargin < 4
    T = 0.25;
end
if nargin < 5
    kou = [0.3445 3.0465 3.0775];
end

E = 100;
r = 0.05;
sigma = 0.15;
XL = -1.5;
XR = 1.5;

dx = (XR - XL)/M;
x = (XL + dx*(0:M))';
x(M/2+1) = 0;
xi = x(2:M);
z = dx*(-M:M)';

switch model
    case 'merton'
        mu = -0.9;
        sj = 0.45;
        g = exp(-(z - mu).^2/(2*sj^2))/sqrt(2*pi*sj^2);
        kappa = exp(mu + sj^2/2) - 1;
        d1 = (XL - xi - mu)/sj;
        d2 = d1 - sj;
        tail1 = E*0.5*erfc(-d1/sqrt(2));
        tail2 = -E*exp(xi + mu + sj^2/2).*(0.5*erfc(-d2/sqrt(2)));
    case 'kou'
        a = kou(1);
        b = 1 - a;
        xi1 = kou(2);
        xi2 = kou(3);
        g = a*xi1*exp(-xi1*z).*(z > 0) + b*xi2*exp(xi2*z).*(z < 0);
        g(M+1) = 0.5*(a*xi1 + b*xi2);
        kappa = a*xi1/(xi1 - 1) + b*xi2/(xi2 + 1) - 1;
        tail1 = E*b*exp(xi2*(XL - xi));
        tail2 = -E*b*xi2/(xi2 + 1)*exp((xi2 + 1)*XL - xi2*xi);
end

c1 = sigma^2/2;
c2 = -(r - sigma^2/2 - lambda*kappa);
c3 = r + lambda;

p.M = M;
p.T = T;
p.E = E;
p.r = r;
p.XL = XL;
p.x = x;
p.dx = dx;
p.lambda = lambda;
p.lower = c1/dx^2 + c2/(2*dx);
p.upper = c1/dx^2 - c2/(2*dx);
p.diag = -2*c1/dx^2 - c3;
p.A = spdiags(repmat([p.lower p.diag p.upper], M-1, 1), -1:1, M-1, M-1);
p.payoff = max(E - E*exp(x), 0);
p.tail1 = lambda*tail1;
p.tail2 = lambda*tail2;
p.g = g;
p.nfft = 2^nextpow2(3*M + 2);
p.ghat = fft(flipud(g), p.nfft);

end
