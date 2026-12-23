function model = changeGrRules(model,rxns,grRules,varargin)
% changeGrRules  Change the grRules of multiple reactions.
%
% Genes in grRules that are not in the model are added to the model.
%
% Parameters
% ----------
% model : struct
%     a model structure to change the gene association.
% rxns : char or cell
%     reaction IDs.
% grRules : char or cell
%     the replacement or additional gene association. ' and ' indicates subunits, ' or '
%     indicates isoenzymes, and brackets '()' separate different instances. A single
%     rule applies to all reactions in rxns. An empty rule ('') removes the gene
%     association when replace is true, and has no effect otherwise.
%
% Name-Value Arguments
% --------------------
% replace : logical
%     true to replace the old gene association with the new association. False to
%     combine them as "(old) or (new)" (default true).
%
% Returns
% -------
% model : struct
%     an updated model structure.
%
% Examples
% --------
%     model = changeGrRules(model, rxns, grRules, replace);

p=parseRAVENargs(varargin, {'replace',true});
replace=p.replace;

rxns=convertCharArray(rxns);
if ischar(grRules)
    grRules={grRules};
end
grRules=reshape(convertCharArray(grRules),[],1);

if isscalar(grRules)
    grRules = repmat(grRules,numel(rxns),1);
end
if ~(numel(grRules)==numel(rxns))
    error('RAVEN:badInput','Number of rxns and grRules should be identical')
end

% Add genes to model
if ~isfield(model,'genes')
    model.genes=cell(0,1);
end
if ~isfield(model,'grRules')
    model.grRules=repmat({''},numel(model.rxns),1);
end
geneList = getGenesFromGrRules(grRules);
genesToAdd.genes=setdiff(geneList,model.genes); % Only keep the genes that are not yet part of the model.genes.
if ~isempty(genesToAdd.genes)
    model=addGenesRaven(model,genesToAdd); % Add genes
end
    
% Find reaction and gene indices
idx=getIndexes(model,rxns,'rxns');

% Change gene associations
if replace==true % Replace old gene associations
    model.grRules(idx)=grRules;
else % Add gene associations, add new gene rules after 'OR'.
    % Only two non-empty rules are combined: '()' cannot be parsed.
    combined=reshape(model.grRules(idx),[],1);
    hasOld=~cellfun(@isempty,combined);
    hasNew=~cellfun(@isempty,grRules);
    both=hasOld & hasNew;
    combined(both)=strcat('(',combined(both),') or (',grRules(both),')');
    combined(~hasOld)=grRules(~hasOld);
    model.grRules(idx)=combined;
end

%Fix grRules and reconstruct rxnGeneMat
[grRules,rxnGeneMat] = standardizeGrRules(model,true);
model.grRules = grRules;
model.rxnGeneMat = rxnGeneMat;
end
