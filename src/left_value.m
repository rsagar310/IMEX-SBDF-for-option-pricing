function v = left_value(p, t)

v = p.E*exp(-p.r*t) - p.E*exp(p.XL);

end
