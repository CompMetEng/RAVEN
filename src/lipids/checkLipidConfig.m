function problems = checkLipidConfig(model, config)
% checkLipidConfig  List the ways in which a lipid config does not fit a pooled model.
%
% The ids of the config are of two kinds. Created ids are those of the species of
% chain-specific classes, of the split reactions and of the reactions that slimer adds. They
% must not be in the model, so that a curation cannot reuse an id that slimer will add.
% Referenced ids are those of the parent metabolites and reactions, the backbone and biomass
% metabolites, the transport reactions and the species of classes with the name style
% 'metabolite'. They must be in the model, so that a renamed or deleted parent is found.
%
% The ids of the pools, the chain metabolites, the SLIME pseudoreactions and the unexpanded
% metabolites, and the ids that slimer generates for species without an id in the config, are
% not checked. slimer stops when it finds a problem with one of these. The Python counterpart
% is raven_toolbox.lipids.validate_config.
%
% Parameters
% ----------
% model : struct
%     pooled RAVEN model.
% config : struct
%     lipid config from readLipidConfig.
%
% Returns
% -------
% problems : cell
%     column of char, one message per problem. Empty when no problem is found.
%
% Examples
% --------
%     config = readLipidConfig('data/yeastgem/config.yml');
%     problems = checkLipidConfig(pooledModel, config);
%     fprintf('%s\n', problems{:});
%
% See also
% --------
% readLipidConfig, slimer, unslimer

problems = cell(0, 1);

inModel = ismember({config.species.metId}, model.mets);
parentInModel = ismember({config.species.parentMet}, model.mets);
splitInModel = ismember({config.species.splitRxnId}, model.rxns);
kept = {config.classes(strcmp({config.classes.nameStyle}, 'metabolite')).name};
isKept = ismember({config.species.lipidClass}, kept);
word = {'not ', ''};
for i = 1:numel(config.species)
    s = config.species(i);
    if ~parentInModel(i)
        problems{end+1, 1} = sprintf('species %s: parent metabolite %s is not in the model', ...
            s.metId, s.parentMet); %#ok<AGROW>
    end
    if inModel(i) ~= isKept(i)
        problems{end+1, 1} = sprintf(['species %s: id is %sin the model, but class ''%s'' is ' ...
            '%sa metabolite class'], s.metId, word{inModel(i) + 1}, s.lipidClass, ...
            word{isKept(i) + 1}); %#ok<AGROW>
    end
    if splitInModel(i)
        problems{end+1, 1} = sprintf('species %s: split reaction %s is in the model', ...
            s.metId, s.splitRxnId); %#ok<AGROW>
    end
end

parentInModel = ismember({config.reactions.parentRxn}, model.rxns);
inModel = ismember({config.reactions.rxnId}, model.rxns);
for i = 1:numel(config.reactions)
    r = config.reactions(i);
    if ~parentInModel(i)
        problems{end+1, 1} = sprintf('reaction %s: parent reaction %s is not in the model', ...
            r.rxnId, r.parentRxn); %#ok<AGROW>
    end
    if inModel(i) && ~strcmp(r.rxnId, r.parentRxn)
        problems{end+1, 1} = sprintf('reaction %s is in the model', r.rxnId); %#ok<AGROW>
    end
end

for i = 1:numel(config.classes)
    c = config.classes(i);
    for met = {c.backboneMet, c.biomassMet}
        if ~isempty(met{1}) && ~ismember(met{1}, model.mets)
            problems{end+1, 1} = sprintf('class %s: metabolite %s is not in the model', ...
                c.name, met{1}); %#ok<AGROW>
        end
    end
    if ~isempty(c.transportRxn) && ~ismember(c.transportRxn, model.rxns)
        problems{end+1, 1} = sprintf('class %s: transport reaction %s is not in the model', ...
            c.name, c.transportRxn); %#ok<AGROW>
    end
end
end
