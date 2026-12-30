function print_rows(label, E)

for i = 1:size(E,1)
    fprintf('%6d', label(i));
    for j = 1:size(E,2)
        if i == 1
            fprintf('  %.4E    -- ', E(i,j));
        else
            fprintf('  %.4E  %.3f', E(i,j), log2(E(i-1,j)/E(i,j)));
        end
    end
    fprintf('\n');
end

end
