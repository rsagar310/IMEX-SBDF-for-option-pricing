function e = final_error(D)

e = sqrt(sum(D(2:end-1,end).^2));

end
