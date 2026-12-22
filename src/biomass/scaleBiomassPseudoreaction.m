function model = scaleBiomassPseudoreaction(model, biomassConfig, componentName, factor)
% scaleBiomassPseudoreaction  Rescale a biomass component pseudoreaction.
%
% Multiply the substrate coefficients of one biomass component
% pseudoreaction by factor and rebalance H+ to preserve charge neutrality.
% The MATLAB counterpart of yeast-GEM's legacy rescalePseudoReaction.
%
% "Substrate" means every metabolite in the pseudoreaction whose
% metabolite name differs from the name of the component's product (the
% component name, or biomassConfig.components{i}.metabolite_name if the
% metabolite has another name); the coefficient of the component's product
% is unchanged. The pseudoreactions listed in the field scale_with of the
% component are rescaled by the same factor in the same way. After rescaling, the coefficient of
% biomassConfig.proton_met is recomputed so that the total charge of the
% pseudoreaction is zero. An error is raised if the model has no
% metCharges field or if a metabolite other than proton_met in the
% pseudoreaction has an undefined (NaN) charge.
%
% Parameters
% ----------
% model : struct
%     RAVEN model struct.
% biomassConfig : struct
%     Struct (see getBiomassFractions).
% componentName : char
%     Name of the component to rescale. It must match
%     biomassConfig.components{i}.name for some i. The metabolite that the
%     pseudoreaction produces must have this name in model.metNames, or the
%     name given in the field metabolite_name of the component; an error is
%     raised otherwise.
% factor : double
%     Factor by which the substrate coefficients are multiplied.
%
% Returns
% -------
% model : struct
%     Modified model.
%
% Examples
% --------
%     model = scaleBiomassPseudoreaction(model, biomassConfig, 'protein', 0.9);
%
% See also
% --------
% getBiomassFractions

comp = findComponent(biomassConfig, componentName);
Hc = find(strcmp(model.mets, biomassConfig.proton_met));
if isempty(Hc)
    error('scaleBiomassPseudoreaction:missingProton', ...
        'Proton metabolite %s not found in model.', biomassConfig.proton_met);
end

productName = componentName;
if isfield(comp, 'metabolite_name') && ~isempty(comp.metabolite_name)
    productName = comp.metabolite_name;
end
model = scaleOne(model, comp.pseudoreaction_name, productName, factor, Hc);

% Pseudoreactions that are rescaled together with this component
if isfield(comp, 'scale_with') && ~isempty(comp.scale_with)
    linked = comp.scale_with;
    if isstruct(linked)
        linked = num2cell(linked);
    end
    for k = 1:numel(linked)
        model = scaleOne(model, linked{k}.pseudoreaction_name, ...
            linked{k}.metabolite_name, factor, Hc);
    end
end
end

function model = scaleOne(model, rxnName, productName, factor, Hc)
rxnPos = find(strcmp(model.rxnNames, rxnName));
if isempty(rxnPos)
    error('scaleBiomassPseudoreaction:missingPseudoreaction', ...
        'No reaction named %s in model.', rxnName);
end
isProd = strcmp(model.metNames, productName);
if ~any(isProd & model.S(:, rxnPos) > 0)
    error('RAVEN:badInput', ['The reaction %s does not produce a metabolite with the name %s. ' ...
        'Give the name of its product in the field metabolite_name of the component.'], ...
        rxnName, productName);
end
scaled = find(model.S(:, rxnPos) ~= 0 & ~isProd);
model.S(scaled, rxnPos) = factor * model.S(scaled, rxnPos);

% Rebalance H+ to keep charge neutrality.
model.S(Hc, rxnPos) = 0;
model.S(Hc, rxnPos) = -chargeResidual(model, rxnPos);
end

function residual = chargeResidual(model, rxnPos)
% Sum of charges over the metabolites that take part in a reaction. Only the
% participants may be summed: S is sparse and 0*NaN is NaN, so any unset
% charge in the model would otherwise poison the result. Summing with
% 'omitnan' instead would treat an unset charge as neutral and silently
% rebalance the reaction to the wrong coefficient.
metIdx = find(model.S(:, rxnPos));
if ~isfield(model, 'metCharges')
    error('scaleBiomassPseudoreaction:noCharges', ...
        ['Cannot rebalance charge: the model has no metCharges field. ' ...
         'Provide metabolite charges, or rescale without charge balancing.']);
end
unknown = metIdx(isnan(model.metCharges(metIdx)));
if ~isempty(unknown)
    error('scaleBiomassPseudoreaction:unknownCharge', ...
        ['Cannot rebalance charge of %s: the following metabolites have no ' ...
         'charge, so the charge balance is unknown rather than zero:\n\t%s'], ...
        model.rxns{rxnPos}, strjoin(model.mets(unknown), ', '));
end
residual = sum(full(model.S(metIdx, rxnPos)) .* model.metCharges(metIdx));
end

function comp = findComponent(cfg, name)
for i = 1:numel(cfg.components)
    if strcmp(cfg.components{i}.name, name)
        comp = cfg.components{i};
        return;
    end
end
error('scaleBiomassPseudoreaction:unknownComponent', ...
    'biomassConfig has no component named %s', name);
end
