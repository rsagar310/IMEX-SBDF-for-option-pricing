function f = source_term(p, t)

f = p.tail1*exp(-p.r*t) + p.tail2;

end
