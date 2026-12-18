function result = Run_COMPASS()
%RUN_COMPASS Click Run to check the synthetic example and reproduce the paper figures.
root = fileparts(mfilename('fullpath'));
savedPath = path;
restore = onCleanup(@() path(savedPath));
addpath(root);
setup_COMPASS();
assert(exist('bwconncomp','file') && exist('imresize','file') && exist('niftiwrite','file'), ...
    'Install MATLAB Image Processing Toolbox before running this example.');
fprintf('1/3  Testing COMPASS on synthetic data...\n');
report = evalc('checks = runtests(fullfile(root,''tests'',''public'',''test_COMPASS_end_to_end.m''));');
if isempty(checks) || ~all([checks.Passed])
    disp(report);
    error('Synthetic example did not pass. See the test output above.');
end
fprintf('Synthetic example passed: expected classes A and E and domain membership verified.\n');
fprintf('2/3  Checking inputs and exporting figures. This can take several minutes...\n');
out = fullfile(root,'paper_replication','output','quick_run');
if ~isfolder(out), mkdir(out); end
target = string(tempname(out));
result = reproduce_COMPASS_paper_figures(OutputRoot=target,UseReferenceOverlays=true);
fprintf('3/3  Checking all manuscript images...\n');
registry = readtable(fullfile(root,'figure_generation','assets','figure_provenance.csv'),'TextType','string');
assert(height(registry)==40 && numel(unique(registry.ManuscriptFile))==40);
files = fullfile(target,'figures',registry.ManuscriptFile);
assert(all(isfile(files)), 'Some expected manuscript files are missing.');
for k=1:numel(files)
    imfinfo(files(k));
end
fprintf('Complete: 40/40 manuscript images verified.\n%s\n',fullfile(target,'figures'));
result.Gallery = fullfile(target,'index.html');
copyfile(fullfile(root,'paper_replication','gallery.html'),result.Gallery);
fprintf('Open the local gallery: %s\n',result.Gallery);
if usejava('desktop')
    try
        web(char(result.Gallery),'-browser');
    catch
        fprintf('Open index.html manually in your browser.\n');
    end
end
end
