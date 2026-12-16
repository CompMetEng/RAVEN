function prepare_fva(modelFile, fvaFile)
% prepare_fva  Flux variability analysis of a model, saved for the chain jobs.
%
% Run once, before the chain array, so that the chains share one FVA.
%
% Parameters
% ----------
% modelFile : char
%     path of a .yml model (readYAMLmodel) or a .mat file with a variable `model`.
% fvaFile : char
%     output .mat file with `allowedBounds`, an nRxns-by-2 matrix [min, max].
%
% Environment
% -----------
% RAVEN_PATH   : folder of the RAVEN checkout (the folder that contains src)
% GUROBI_MATLAB: folder with gurobi.m (optional if gurobi is already on the path)

setup_paths();
model = load_model(modelFile);
tic;
[mn, mx] = getAllowedBounds(model);
allowedBounds = [mn(:), mx(:)]; %#ok<NASGU>
fprintf('FVA of %d reactions took %.1f s\n', numel(model.rxns), toc);
save(fvaFile, 'allowedBounds', '-v7.3');
end
