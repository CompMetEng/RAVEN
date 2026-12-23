function package_addon(ravenDir, version, outFile, identifier)
% package_addon  Pack a RAVEN folder as a MATLAB Add-On (.mltbx).
%
% ravenDir  folder with RAVEN, including the binaries of all platforms
% version   version of the Add-On, three numbers separated by dots
% outFile   path of the .mltbx file
% identifier  identifier of the Add-On (the same for every version, so that an installed
%            Add-On is upgraded and not duplicated)
%
% The Add-On is named 'RAVEN Toolbox', as its entry on MATLAB File Exchange. The name contains
% 'RAVEN', by which checkRaven finds it in the list of installed Add-Ons.

assert(~isempty(char(identifier)), 'the identifier of the Add-On is empty');
ravenDir = char(ravenDir);
assert(~isempty(regexp(version, '^\d+\.\d+\.\d+$', 'once')), 'the version must be three numbers, not %s', version);
paths = strsplit(genpath(ravenDir), pathsep);
paths = paths(~contains(paths, [filesep '.git']) & ~contains(paths, [filesep 'docs']) & ~contains(paths, [filesep 'tests']) & ~cellfun(@isempty, paths));
% only folders that hold files can be on the path of the Add-On
hasFiles = false(size(paths));
for k = 1:numel(paths)
    d = dir(paths{k});
    hasFiles(k) = any(~[d.isdir]);
end
paths = paths(hasFiles);
opts = matlab.addons.toolbox.ToolboxOptions(ravenDir, char(identifier));
opts.ToolboxName = 'RAVEN Toolbox';
opts.ToolboxVersion = version;
opts.Summary = 'Reconstruction, Analysis and Visualization of Metabolic Networks';
opts.ToolboxMatlabPath = paths;
opts.OutputFile = outFile;
matlab.addons.toolbox.packageToolbox(opts);
fprintf('wrote %s\n', outFile);
end
