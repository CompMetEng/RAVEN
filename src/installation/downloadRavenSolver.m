function downloadRavenSolver(solver)
% downloadRavenSolver  Download the MEX interface of a solver on demand.
%
% Downloads the MEX interface of GLPK, SCIP or HiGHS from the toolbox-assets
% repository (https://github.com/CompMetEng/toolbox-assets) into the
% src/external folder of RAVEN. Only the bundle of the current platform is
% fetched, and only when the compiled file for the MATLAB of the user is
% missing. The bundles contain the solver library linked statically, the MATLAB
% wrapper (glpk.m, scip.m and scipvar.m, or callhighs.m) and the licence texts. The platforms
% are Linux x86_64, macOS Apple silicon, macOS Intel and Windows x86_64.
%
% The download requires an internet connection. The checksum of the download is
% verified as described in fetchToolboxAsset.
%
% Parameters
% ----------
% solver : char
%     'glpk' (folder src/external/GLPKmex), 'scip' (folder src/external/scip) or
%     'highs' (folder src/external/highs). Defaults to 'glpk' and 'scip'.
%
% Examples
% --------
% downloadRavenSolver('scip')
%
% See also fetchToolboxAsset, downloadRavenBinaries, setRavenSolver.

if nargin < 1 || isempty(solver)
    solver = {'glpk','scip'};
elseif ischar(solver)
    solver = {solver};
end

ravenDir = findRAVENroot();

switch computer('arch')
    case 'glnxa64'
        plat = 'linux-x86_64';
    case 'maca64'
        plat = 'macos-arm64';
    case 'maci64'
        plat = 'macos-x86_64';
    case 'win64'
        plat = 'windows-x86_64';
    otherwise
        error('RAVEN:downloadRavenSolver:platform','No solver bundle exists for the platform %s.',computer('arch'));
end

for i = 1:numel(solver)
    switch solver{i}
        case 'glpk'
            version = '5.0';
            bundle = 'glpkmex';
            destDir = fullfile(ravenDir,'src','external','GLPKmex');
            mexName = 'glpkcc';
        case 'scip'
            version = '9.2.4';
            bundle = 'scipmex';
            destDir = fullfile(ravenDir,'src','external','scip');
            mexName = 'scip';
        case 'highs'
            version = '1.15.1';
            bundle = 'highsmex';
            destDir = fullfile(ravenDir,'src','external','highs');
            mexName = 'highsmex';
        otherwise
            error('RAVEN:downloadRavenSolver:solver','Unknown solver ''%s''; use ''glpk'', ''scip'' or ''highs''.',solver{i});
    end
    if isfile(fullfile(destDir,[mexName '.' mexext]))
        continue;   % already present
    end
    tag = [bundle '-' version];
    asset = [bundle '-' version '-' plat '.zip'];
    zipPath = fetchToolboxAsset(fullfile(ravenDir,'src','external'),tag,asset);
    unzip(zipPath,destDir);
    delete(zipPath);
    if ~isfile(fullfile(destDir,[mexName '.' mexext]))
        error('RAVEN:downloadRavenSolver:content','The bundle %s does not contain %s.%s.',asset,mexName,mexext);
    end
end
end
