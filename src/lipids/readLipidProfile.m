function profile = readLipidProfile(configYml)
% readLipidProfile  Read the lipid_conversion: section of a config.yml.
%
% The profile holds the names by which unslimer reads a SLIME model: the ids of its
% pseudoreactions, the classes that stay chain-specific, the fatty acid and acyl-CoA names of
% the chains, the classes found by a name template and the reactions that merge. The Python
% counterpart is raven_toolbox.lipids.read_profile.
%
% Parameters
% ----------
% configYml : char
%     path to config.yml.
%
% Returns
% -------
% profile : struct
%     struct with the fields
%
%     - slimeLayer : struct with the ids backbone_rxn, chain_rxn, merge_rxn,
%       backbone_exchange, chain_exchange, backbone_met, chain_met and lipid_met.
%     - excludedClasses : cell of class names.
%     - chainNames : struct array with label, fattyAcid (char) and acylCoa (cell).
%     - lookupClasses : struct array with class and template (the text {fatty_acid} is
%       replaced by the fatty acid name).
%     - mergeNames : struct array with name and members (cell).
%
% See also
% --------
% readLipidConfig, parseYAML

doc = parseYAML(configYml);
if ~isfield(doc, 'lipid_conversion') || ~isstruct(doc.lipid_conversion)
    error('readLipidProfile:noSection', '%s has no lipid_conversion: section', configYml);
end
raw = doc.lipid_conversion;
required = {'backbone_rxn', 'chain_rxn', 'merge_rxn', 'backbone_exchange', ...
    'chain_exchange', 'backbone_met', 'chain_met', 'lipid_met'};
if ~isfield(raw, 'slime_layer')
    missing = required;
else
    missing = setdiff(required, fieldnames(raw.slime_layer));
end
if ~isempty(missing)
    error('readLipidProfile:missingLayer', 'lipid_conversion.slime_layer lacks %s', ...
        strjoin(missing, ', '));
end
profile.slimeLayer = raw.slime_layer;
profile.excludedClasses = cellStr(raw, 'excluded_classes');

profile.chainNames = struct('label', {}, 'fattyAcid', {}, 'acylCoa', {});
for e = entries(raw, 'chain_names')
    profile.chainNames(end+1) = struct('label', text(e{1}, 'label'), ...
        'fattyAcid', text(e{1}, 'fatty_acid'), 'acylCoa', {cellStr(e{1}, 'acyl_coa')}); %#ok<AGROW>
end
profile.lookupClasses = struct('class', {}, 'template', {});
for e = entries(raw, 'lookup_classes')
    profile.lookupClasses(end+1) = struct('class', text(e{1}, 'class'), ...
        'template', text(e{1}, 'template')); %#ok<AGROW>
end
profile.mergeNames = struct('name', {}, 'members', {});
for e = entries(raw, 'merge_names')
    profile.mergeNames(end+1) = struct('name', text(e{1}, 'name'), ...
        'members', {cellStr(e{1}, 'members')}); %#ok<AGROW>
end
end

function out = entries(s, field)
out = {};
if isfield(s, field) && ~isempty(s.(field))
    out = s.(field);
    if ~iscell(out)
        out = {out};
    end
    out = out(:)';
end
end

function out = cellStr(s, field)
out = cellfun(@(x) char(string(x)), entries(s, field), 'UniformOutput', false);
end

function out = text(s, field)
if isfield(s, field) && ~isempty(s.(field))
    out = char(string(s.(field)));
else
    out = '';
end
end
