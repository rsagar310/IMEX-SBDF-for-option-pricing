function e = max_error(D)

e = max(sqrt(sum(D(2:end-1,3:end).^2, 1)));

end
