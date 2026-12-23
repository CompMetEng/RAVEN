function [grRules,rxnGeneMat,indexes2check] = standardizeGrRules(model,varargin)
% standardizeGrRules  Standardise gene-reaction rules in a model.
%
% The grRules are standardised according to the following:
%
% - No overall containing brackets
% - Only enzyme complexes are enclosed in brackets
% - The operators are written as " and " and " or "
%
% A rxnGeneMat matrix consistent with the standardised grRules is created.
% grRules that are not in disjunctive normal form (an "or" nested inside an
% "and") or that cannot be parsed are not standardised, apart from the
% removal of double spaces, spaces inside brackets and uppercase operators.
% The function throws an error if the model has no grRules field.
%
% Parameters
% ----------
% model : struct
%     a model structure.
%
% Name-Value Arguments
% --------------------
% embedded : logical
%     if true, suppresses the console warning about grRules that are not in
%     disjunctive normal form or cannot be parsed, for use when this
%     function is called inside another RAVEN function that handles
%     reporting itself (default false).
%
% Returns
% -------
% grRules : cell
%     [nRxns x 1] cell array with the standardised grRules.
% rxnGeneMat : double
%     [nRxns x nGenes] sparse matrix consistent with the standardised
%     grRules.
% indexes2check : double
%     indices of the grRules that are not in disjunctive normal form or
%     cannot be parsed. These grRules need a manual check.
%
% Examples
% --------
%     [grRules, rxnGeneMat, indexes2check] = standardizeGrRules(model, embedded);
%
% Notes
% -----
% If used in a model reconstruction or modification pipeline, run this
% function first.

p=parseRAVENargs(varargin, {'embedded',false});
embedded=p.embedded;
if ~isfield(model,'grRules')
    error('RAVEN:badInput','The model does not have a grRules field.')
end

%Each distinct rule is parsed once. A genome-scale model repeats many of them
originalGrRules=grRulesPreparation(model.grRules(:));
[uniqueRules,~,ruleIndex]=unique(originalGrRules);
issues=findPotentialErrors(struct('rxns',{uniqueRules},'grRules',{uniqueRules}));
toCheck=false(numel(uniqueRules),1);
if ~isempty(issues)
    toCheck(vertcat(issues.index))=true;
end
indexes2check=find(toCheck(ruleIndex));

if ~isempty(indexes2check) && ~embedded
    %Escaped: rxn id and grRule are arbitrary model text and may
    %contain "%", which sprintf/warning would otherwise misread as a
    %format directive and truncate the rest of the message.
    esc=@(s) strrep(s,'%','%%');
    STR=['Potentially problematic ") AND (", ") AND" or "AND ("relat' ...
         'ionships found in\n\n'];
    for i=indexes2check'
        STR=[STR '  - grRule #' esc(model.rxns{i}) ': ' esc(originalGrRules{i}) '\n']; %#ok<AGROW>
    end
    STR=[STR '\n This kind of relationships should only be present ' ...
         'in reactions catalysed by complexes of isoenzymes e.g.\n\n' ...
         '  - (G1 or G2) and (G3 or G4)\n\n For these cases modify ' ...
         'the grRules manually, writing all the possible combinations ' ...
         'e.g.\n\n  - (G1 and G3) or (G1 and G4) or (G2 and G3) or ' ...
         '(G2 and G4)\n\n For other cases modify the correspondent ' ...
         'grRules avoiding:\n\n  1) Overall container brackets, e.g.' ...
         '\n        "(G1 and G2)" should be "G1 and G2"\n\n  2) ' ...
         'Single unit enzymes enclosed into brackets, e.g.\n        ' ...
         '"(G1)" should be "G1"\n\n  3) The use of uppercases for ' ...
         'logical operators, e.g.\n        "G1 OR G2" should be "G1 ' ...
         'or G2"\n\n  4) Unbalanced brackets, e.g.\n        "((G1 ' ...
         'and G2) or G3" should be "(G1 and G2) or G3"\n'];
    %warning() re-parses its argument as a format string too, so the
    %already-resolved text must be passed via '%s', not directly.
    warning('%s', sprintf(STR))
end

%Standardize the rules without issues. The others are left as they are
newRules=uniqueRules;
for i=find(~toCheck)'
    geneSets=grRuleToDNF(uniqueRules{i});
    newRules{i}=joinGeneSets(geneSets);
end
grRules=newRules(ruleIndex);

%Map the genes in the rules to model.genes. Ids that differ only in case are
%different genes; case is ignored only for an id that is not in the model and
%matches a single gene. Genes that are not in the model are left out
[ruleGenes,ruleGeneMat]=getGenesFromGrRules(uniqueRules);
[found,geneIndex]=ismember(ruleGenes,model.genes);
if any(~found) && ~isempty(model.genes)
    [lowerGenes,~,lowerIndex]=unique(lower(model.genes(:)));
    isSingle=accumarray(lowerIndex(:),1)==1;
    [~,firstGene]=ismember(lowerGenes,lower(model.genes(:)));
    [inLower,position]=ismember(lower(ruleGenes),lowerGenes);
    inLower(inLower)=isSingle(position(inLower));
    useLower=~found & inLower;
    geneIndex(useLower)=firstGene(position(useLower));
    found=found | useLower;
end
toModelGenes=sparse(find(found),geneIndex(found),1,numel(ruleGenes),numel(model.genes));
rxnGeneMat=double(ruleGeneMat(ruleIndex,:)*toModelGenes~=0);
end

function rule=joinGeneSets(geneSets)
%Write the gene sets of a rule in disjunctive normal form, with brackets around
%a complex only if the rule has more than one set
rule=cellfun(@(x) strjoin(x,' and '),geneSets,'UniformOutput',false);
if numel(rule)>1
    isComplex=cellfun(@numel,geneSets)>1;
    rule(isComplex)=strcat('(',rule(isComplex),')');
end
rule=strjoin(rule,' or ');
end

function grRules = grRulesPreparation(grRules)
%Remove unnecessary blanks
grRules(cellfun(@isempty,grRules))={''};
grRules=strtrim(regexprep(grRules,'\s+',' '));
grRules=strrep(grRules,'( ','(');
grRules=strrep(grRules,' )',')');
% Make sure that AND and OR strings are in lowercase
grRules=regexprep(grRules,'(?<=[\s)])and(?=[\s(])','and','ignorecase');
grRules=regexprep(grRules,'(?<=[\s)])or(?=[\s(])','or','ignorecase');
end
