function run_all

opts.format = 'html';
opts.outputDir = 'published'; % code, printed output and figures
opts.figureSnapMethod = 'print'; % also captures figures when run without a display
scripts = {'scanner.m', 'part1.m', 'part2.m', 'part3.m', 'discussion_q1.m', 'd3_step1.m', 'd3_step3.m'};

for k = 1:numel(scripts)
    publish(scripts{k}, opts);
    close all;
end

end
