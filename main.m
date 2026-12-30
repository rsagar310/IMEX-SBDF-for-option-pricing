function main(list)

if nargin < 1
    list = 2:10;
end

folder = fileparts(mfilename('fullpath'));
addpath(fullfile(folder, 'src'));
addpath(fullfile(folder, 'tables'));

for k = list
    fprintf('\nTable %d\n', k);
    feval(sprintf('table%d', k));
end

end
