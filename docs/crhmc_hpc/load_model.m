function model = load_model(modelFile)
% load_model  Read a model from a .yml file or from a .mat file with a variable `model`.
[~, ~, ext] = fileparts(modelFile);
if strcmpi(ext, '.mat')
    L = load(modelFile, 'model');
    model = L.model;
else
    model = readYAMLmodel(modelFile);
end
end
