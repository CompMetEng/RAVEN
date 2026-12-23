function [reducedModel, removedRxns, indexedDuplicateRxns]=contractModel(model,varargin)
% contractModel  Contract a model by merging identical reactions.
%
% simplifyModel runs contractModel for its deleteDuplicates option. If the duplicated
% reactions have "_EXP_*" suffixes (where * is a digit), the model has passed through
% expandModel, and the function removes these suffixes.
%
% The gene associations and EC numbers of merged reactions are combined. The merged
% reaction keeps the widest bounds and the largest objective coefficient, and a warning
% is given when the duplicates differ in these. A reversible duplicate that is written in
% the opposite direction is first turned with reverseRxns. The merged reaction is
% reversible if any of the duplicates is. findDuplicateRxns lists duplicate reactions
% without changing the model.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% distReverse : logical
%     true to treat reactions with the same metabolites but different reversibility as
%     different reactions (default true).
% mets : char or cell
%     metabolite ids as a string or a cell array of strings; only the reactions that
%     involve these metabolites are checked for duplication (default: all reactions).
%     replaceMets uses this option.
%
% Returns
% -------
% reducedModel : struct
%     a model structure without duplicate reactions.
% removedRxns : cell
%     cell array with the ids of the removed duplicate reactions.
% indexedDuplicateRxns : cell
%     cell array with one entry per reaction of reducedModel, holding the ids of the
%     duplicates removed into that reaction (multiple ids separated by semicolon).
%
% Examples
% --------
%     [reducedModel, removedRxns, indexedDuplicateRxns] = contractModel(model, distReverse, mets);

p=parseRAVENargs(varargin, {'distReverse',true; 'mets',[]});
distReverse=p.distReverse;
mets=p.mets;

%First sort the model so that reversible reactions are in the same
%direction
modelS=sortModel(model,true);

%Get a list of duplicate reactions
if distReverse
    x=[modelS.S; model.rev']';
else
    x=modelS.S';
end
if ~isempty(mets)
    toCheck = getIndexes(model,mets,'mets');
    [~, toCheck] = find(modelS.S(toCheck,:));
    x = [x, (1:size(x,1))']; % Make all other rxns unique by additional column 
    x(toCheck,end) = 0;
end

[~,I,J] = unique(x,'rows','first');

%Initialize cell array of indexedDuplicateRxns
indexedDuplicateRxns=cell(numel(model.rxns),1);
indexedDuplicateRxns(:)={''};

duplicateRxns=setdiff(1:numel(model.rxns),I);
mergeTo=I(J(duplicateRxns));

mergedRxns=unique(mergeTo);

%Turn the duplicates that are written in the opposite direction of the reaction
%that they are merged into, so that their bounds can be compared
isTurned=full(any(modelS.S~=model.S,1))';
opposite=isTurned(duplicateRxns(:))~=isTurned(mergeTo(:));
model=reverseRxns(model,model.rxns(duplicateRxns(opposite)));

%Now add all the info from this one. Print a warning if they have different
%bounds or objective function coefficients. Uses the widest bounds and
%largest magnitude of objective coefficient
for i=1:numel(mergedRxns)
    duplRxn=transpose([mergedRxns(i),duplicateRxns(mergeTo==mergedRxns(i))]);
    if numel(unique(model.lb(duplRxn)))>1
        EM=['Duplicates of reaction ' model.rxns{mergedRxns(i)} ' have different lower bound. Uses the most negative/smallest lower bound'];
        warning('RAVEN:warning', '%s', EM);
        model.lb(mergedRxns(i))=min(model.lb(duplRxn));
    end
    if numel(unique(model.ub(duplRxn)))>1
        EM=['Duplicates of reaction ' model.rxns{mergedRxns(i)} ' have different upper bound. Uses the most positive/largest upper bound'];
        warning('RAVEN:warning', '%s', EM);
        model.ub(mergedRxns(i))=max(model.ub(duplRxn));
    end
    if numel(unique(model.c(duplRxn)))>1
        EM=['Duplicates of reaction ' model.rxns{mergedRxns(i)} ' has a different objective function coefficient. Uses the largest coefficient'];
        warning('RAVEN:warning', '%s', EM);
        model.c(mergedRxns(i))=max(model.c(duplRxn));
    end
    model.rev(mergedRxns(i))=any(model.rev(duplRxn)~=0);
    if isfield(model,'grRules')
        model.grRules{mergedRxns(i)}=joinRules(model.grRules(duplRxn));
    end
    if isfield(model,'eccodes')
        codes=strtrim(strsplit(strjoin(model.eccodes(duplRxn)',';'),';'));
        codes=unique(codes(~cellfun(@isempty,codes)));
        model.eccodes{mergedRxns(i)}=strjoin(codes,';');
    end
    %Generate indexedDuplicateRxns cell array
    if numel(duplRxn)==2
        indexedDuplicateRxns{duplRxn(1)}=model.rxns{duplRxn(2)};
    else
        indexedDuplicateRxns{duplRxn(1)}=strjoin(model.rxns(duplRxn(2:end)),';');
    end
    %If all reactions have _EXP_* (where * is digit) as suffix, then the
    %model had passed through expandModel(), and these suffixes are removed.
    if all(~cellfun(@isempty,regexp(model.rxns(duplRxn),'_EXP_\d+$')))
        model.rxns(duplRxn(1))=regexprep(model.rxns(duplRxn(1)),'_EXP_\d+$','');
    end
end

%Delete the duplicate reactions
reducedModel=removeReactions(model,duplicateRxns);
removedRxns=model.rxns(duplicateRxns);
[~, index]=ismember(reducedModel.rxns,model.rxns);
indexedDuplicateRxns=indexedDuplicateRxns(index);

if isfield(reducedModel,'rxnGeneMat') && isfield(reducedModel,'grRules')
    %Fix grRules and reconstruct rxnGeneMat
    [grRules,rxnGeneMat] = standardizeGrRules(reducedModel,true);
    reducedModel.grRules = grRules;
    reducedModel.rxnGeneMat = rxnGeneMat;
end
end

function rule=joinRules(rules)
%Join the grRules of duplicate reactions with OR. Each isozyme is written once;
%a rule that cannot be parsed is kept as it is
rules=unique(strtrim(rules(~cellfun(@isempty,rules))));
terms={};
for i=1:numel(rules)
    try
        terms=[terms isozymes(parseGrRule(rules{i}))]; %#ok<AGROW>
    catch ME
        if ~strcmp(ME.identifier,'RAVEN:badGrRule')
            rethrow(ME)
        end
        terms=[terms rules(i)]; %#ok<AGROW>
    end
end
terms=unique(terms);
if numel(terms)>1
    isComplex=contains(terms,' and ');
    terms(isComplex)=strcat('(',terms(isComplex),')');
end
rule=strjoin(terms,' or ');
end

function terms=isozymes(tree)
%The operands of the outermost OR of a grRule, as strings
if isempty(tree)
    terms={};
elseif strcmp(tree.type,'or')
    terms=cellfun(@isozymes,tree.children,'UniformOutput',false);
    terms=[terms{:}];
else
    terms={grRuleToString(tree)};
end
end
