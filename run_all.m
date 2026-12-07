function run_all

opts.format = 'html';
opts.outputDir = 'published'; % code, printed output and figures
opts.figureSnapMethod = 'print'; % also captures figures when run without a display
scripts = {'scanner.m', 'part1.m', 'part2.m', 'part3.m'}; % part3 needs results from part2

for k = 1:numel(scripts)
    publish(scripts{k}, opts);
    close all;
end

end
