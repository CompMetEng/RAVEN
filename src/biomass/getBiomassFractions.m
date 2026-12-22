function fractions = getBiomassFractions(model, biomassConfig)
% getBiomassFractions  Compute mass fraction per biomass component.
%
% Compute the mass fraction (g/gDW) per biomass component plus the total.
% The MATLAB counterpart of yeast-GEM's legacy sumBioMass.
%
% The biomassConfig struct describes the per-organism biomass layout (see
% Parameters). A component contributes 0 when its pseudoreaction is missing
% from the model or has no substrates. For a component whose pseudoreaction
% exists and has substrates, and whose mass_strategy is not 'grams', an error
% is raised when the molecular weight of a substrate is 0 (an empty
% metFormula field, or a formula that consists only of R), when its formula
% contains an element outside the built-in element table or parentheses, or
% when mass_strategy is unknown. The counts in a formula can have decimals. A
% component with an unknown mass_strategy whose pseudoreaction is missing or
% has no substrates contributes 0 without an error.
%
% Parameters
% ----------
% model : struct
%     RAVEN model struct.
% biomassConfig : struct
%     Struct describing the biomass layout, with fields:
%
%     - biomass_rxn : rxn id of the top-level biomass pseudoreaction.
%     - proton_met : (optional) met id of cytosolic H+. It balances the charge of
%       the pseudoreactions and does not count in the mass fractions.
%     - components : cell array of component structs, each with fields:
%
%       - name : component name (for example 'protein').
%       - pseudoreaction_name : model.rxnNames entry to identify the
%         pseudoreaction.
%       - mass_strategy : 'mw', 'mw_minus_2h', 'mw_minus_water' or
%         'grams' (see Notes).
%       - metabolite_name : (optional) name of the metabolite that the
%         pseudoreaction produces, if it is not the component name (for
%         example 'lipid backbone' for the component lipid_backbone). Used
%         by scaleBiomassPseudoreaction.
%       - scale_with : (optional) pseudoreactions that
%         scaleBiomassPseudoreaction rescales together with this one, but
%         that do not count in the mass fractions: a struct array (or cell
%         array of structs) with the fields pseudoreaction_name and
%         metabolite_name (the produced metabolite).
%     - metabolite_mass : (optional) molar masses in g/mol of metabolites
%       whose formula does not give them, such as a lipid class with R
%       groups in its formula (R counts as zero mass): a struct array (or
%       cell array of structs) with the fields id (model.mets entry) and
%       mass (finite, above zero). This mass is used instead of the one
%       from the formula; the offset of the strategy still applies. For
%       the mass_strategy 'grams' it marks a metabolite whose
%       stoichiometry is in mmol/gDW, such as a sterol among lipid
%       backbones.
%
% Returns
% -------
% fractions : struct
%     Struct with one field per component name and a field 'total'
%     (for example fractions.protein and fractions.RNA). All values are in
%     g/gDW.
%
% Examples
% --------
%     fractions = getBiomassFractions(model, biomassConfig);
%
% Notes
% -----
% mass_strategy values:
%
%     'mw'              MW from chemical formula
%     'mw_minus_2h'     MW - 2.016 g/mol (two protons released per charged
%                       tRNA; protein pseudoreaction substrates)
%     'mw_minus_water'  MW - 18.015 g/mol (water released per
%                       polymerisation step; RNA and DNA)
%     'grams'           stoichiometry is already in g/gDW (lipid backbone),
%                       except for the metabolites in metabolite_mass

massIds = cell(0, 1);
masses = zeros(0, 1);
if isfield(biomassConfig, 'metabolite_mass') && ~isempty(biomassConfig.metabolite_mass)
    given = biomassConfig.metabolite_mass;
    if isstruct(given)
        given = num2cell(given);
    end
    for i = 1:numel(given)
        mass = given{i}.mass;
        if ~(isnumeric(mass) && isscalar(mass) && isfinite(mass) && mass > 0)
            error('getBiomassFractions:invalidMetaboliteMass', ...
                'The molar mass of %s must be finite and above zero.', given{i}.id);
        end
        massIds{end+1, 1} = given{i}.id; %#ok<AGROW>
        masses(end+1, 1) = mass; %#ok<AGROW>
    end
end

protonMet = '';
if isfield(biomassConfig, 'proton_met')
    protonMet = biomassConfig.proton_met;
end

fractions = struct();
total = 0;
for i = 1:numel(biomassConfig.components)
    comp = biomassConfig.components{i};
    f = computeComponentFraction(model, comp, massIds, masses, protonMet);
    fractions.(comp.name) = f;
    total = total + f;
end
fractions.total = total;
end

function f = computeComponentFraction(model, comp, massIds, masses, protonMet)
rxnPos = strcmp(model.rxnNames, comp.pseudoreaction_name);
if ~any(rxnPos)
    f = 0;
    return;
end
S_col = model.S(:, rxnPos);
isSub = find(S_col < 0 & ~strcmp(model.mets, protonMet));
if isempty(isSub)
    f = 0;
    return;
end
[isGiven, given] = ismember(model.mets(isSub), massIds);
if strcmp(comp.mass_strategy, 'grams')
    gramsPerUnit = ones(numel(isSub), 1);
    gramsPerUnit(isGiven) = masses(given(isGiven)) / 1000;
    f = full(-sum(S_col(isSub) .* gramsPerUnit));
    return;
end
offset = mwOffset(comp.mass_strategy);
MWs = zeros(numel(isSub), 1);
MWs(isGiven) = masses(given(isGiven));
MWs(~isGiven) = formulaMasses(model.metFormulas(isSub(~isGiven)));
zeroMW = MWs == 0;
if any(zeroMW)
    error('getBiomassFractions:emptyFormula', ...
        'Biomass metabolite %s has an empty metFormula field.', ...
        model.mets{isSub(find(zeroMW, 1))});
end
MWs = MWs + offset;
f = full(-sum(S_col(isSub) .* MWs) / 1000);
end

function offset = mwOffset(strategy)
switch strategy
    case 'mw'
        offset = 0;
    case 'mw_minus_2h'
        offset = -2.016;
    case 'mw_minus_water'
        offset = -18.015;
    otherwise
        error('getBiomassFractions:unknownStrategy', ...
            'Unknown mass_strategy: %s', strategy);
end
end

function MWs = formulaMasses(formulas)
% Molecular weights in g/mol, 0 for an empty formula and for R groups. The
% atomic masses are those of the lipid functions.
elem = {'C', 12.01; 'H', 1.008; 'N', 14.007; 'O', 15.999; ...
        'P', 30.974; 'S', 32.06; 'R', 0; ...
        'Fe', 55.845; 'K', 39.098; 'Na', 22.99; 'Cl', 35.45; ...
        'Mn', 54.938; 'Zn', 65.38; 'Ca', 40.078; 'Mg', 24.305; 'Cu', 63.546};
[elements, counts, exitFlag] = parseFormulas(formulas);
[known, idx] = ismember(elements.abbrevs, elem(:, 1));
bad = exitFlag == -1 | any(counts(:, ~known) > 0, 2);
if any(bad)
    error('getBiomassFractions:unknownElement', ...
        'Cannot calculate the mass of the formula %s: it cannot be read or has an unknown element.', ...
        formulas{find(bad, 1)});
end
MWs = counts * reshape([elem{idx, 2}], [], 1);
end
