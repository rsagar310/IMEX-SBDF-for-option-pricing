function w = greeks(p, v, name)

i = p.M/2 + (-29:31);
S = p.E*exp(p.x(i));
vx = (v(i+1) - v(i-1))/(2*p.dx);
vxx = (v(i+1) - 2*v(i) + v(i-1))/p.dx^2;

if strcmp(name, 'delta')
    w = vx./S;
else
    w = (vxx - vx)./S.^2;
end

end
