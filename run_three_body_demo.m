function results = run_three_body_demo()
%RUN_THREE_BODY_DEMO Compare the effects of Hamiltonian priors and weak testing.
%   From this folder in MATLAB, run: results = run_three_body_demo();
%   Each noise level uses one reproducible observation shared by all methods.
oldRng = rng();
cleanup = onCleanup(@() rng(oldRng));
problem = buildPaperThreeBodyProblem();
cfg = three_body_config();
% Common regression settings for the four configurations in this example.
cfg.trimTau = 0.001;
cfg.rrTolerance = 1.7e-5;

seed = 42;
levels = [0 1 5 10 25];
[~,~,dictionary] = three_body_dictionary(problem.cleanState(1,:));
records = cell(numel(levels)*numel(cfg.configNames),1);
scores = zeros(numel(cfg.configNames),numel(levels));
row = 0;
for n = 1:numel(levels)
    percent = levels(n);
    observations = problem.noiseBuilder(problem.cleanState,percent/100,seed);
    cases = fit_three_body_cases(observations,problem.time,cfg);
    for k = 1:numel(cases)
        truth = dictionary.truthBase;
        coordinates = "equation-feature";
        if k > 2
            truth = dictionary.truthPrior;
            coordinates = "Hamiltonian";
        end
        m = supportMetrics(cases(k).coefficient,truth,1e-7);
        scores(k,n) = m.F1;
        row = row+1;
        records{row} = struct('NoisePercent',percent,'Seed',seed, ...
            'Configuration',cfg.configNames(k),'NativeCoordinates',coordinates, ...
            'F1',m.F1,'ExactSupport',m.ExactSupport,'FalsePositives',m.FalsePositives, ...
            'FalseNegatives',m.FalseNegatives,'CoefficientError',m.CoefficientError);
    end
end
results = struct2table(vertcat(records{:}));
here = fileparts(mfilename('fullpath'));
outputDir = fullfile(here,'output');
if ~isfolder(outputDir), mkdir(outputDir); end
outputFile = fullfile(outputDir,'demo_results.csv');
writetable(results,outputFile);
comparisonFile = fullfile(outputDir,'prior_weak_comparison.csv');
strong = results(results.Configuration=="prior/strong",:);
weak = results(results.Configuration=="PriorIDENT",:);
assert(isequal(strong.NoisePercent,weak.NoisePercent,levels.') && ...
    isequal(strong.Seed,weak.Seed));
comparison = table(strong.NoisePercent, strong.Seed, strong.F1, weak.F1, weak.F1-strong.F1, ...
    strong.CoefficientError, weak.CoefficientError, strong.ExactSupport, weak.ExactSupport, ...
    VariableNames={'NoisePercent','Seed','PriorStrongF1','PriorIDENTF1','DeltaF1', ...
    'PriorStrongCoefficientError','PriorIDENTCoefficientError','PriorStrongExactSupport','PriorIDENTExactSupport'});
writetable(comparison,comparisonFile);

fprintf('Support recovery F1 | one observation per noise level (seed %d)\n',seed);
fprintf('%-18s','Configuration');
for percent = levels
    fprintf(' %8s',sprintf('%d%%',percent));
end
fprintf('\n');
for k = 1:numel(cfg.configNames)
    fprintf('%-18s',cfg.configNames(k));
    fprintf(' %8.3f',scores(k,:));
    fprintf('\n');
end
fprintf('\nCompare prior vs. no-prior within each regression form in the table above.\n');
fprintf('\nSame Hamiltonian dictionary: coefficient error at the two added levels\n');
fprintf('%-10s %16s %16s\n','Noise','prior/strong','PriorIDENT');
for k = find(ismember(comparison.NoisePercent,[5 25])).'
    fprintf('%-10s %16.4g %16.4g\n',sprintf('%d%%',comparison.NoisePercent(k)), ...
        comparison.PriorStrongCoefficientError(k),comparison.PriorIDENTCoefficientError(k));
end
fprintf('\nAll results: %s\nHamiltonian comparison: %s\n',outputFile,comparisonFile);
end
