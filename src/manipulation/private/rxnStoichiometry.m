function [model,S,reversible]=rxnStoichiometry(model,rxns,eqnType,compartment,allowNewMets)
% rxnStoichiometry  Get the columns of S for reactions given as equations or coefficients.
%
% rxns is a struct with the field rxns and either equations, or mets, stoichCoeffs and lb
% (optionally ub), as in addRxns. Metabolites that are not in the model are added to it if
% allowNewMets is true or a prefix for their ids. S has one row per metabolite of the
% returned model.
if ischar(eqnType) || isstring(eqnType)
    [isAlias,eqnTypeNumber]=ismember(lower(char(eqnType)),{'id','name','name[comp]'});
    if ~isAlias
        error('RAVEN:badInput', '%s', ['Unknown eqnType string "' char(eqnType) '". Use ''id'', ''name'', or ''name[comp]''.']);
    end
    eqnType=eqnTypeNumber;
end
if ~isnumeric(eqnType) || ~isscalar(eqnType) || ~ismember(eqnType,[1 2 3])
    error('RAVEN:badInput','eqnType must be 1, 2, or 3, or one of the string aliases ''id'', ''name'', ''name[comp]''');
end
prefix='m_';
if ischar(allowNewMets) || isstring(allowNewMets)
    prefix=char(allowNewMets);
    allowNewMets=~isempty(prefix);
end
allowNewMets=~isempty(allowNewMets) && allowNewMets~=0;
compartment=char(compartment);
if (eqnType==2 || (eqnType==1 && allowNewMets)) && ~ismember(compartment,model.comps)
    error('RAVEN:badInput','compartment must match one of the compartments in model.comps');
end

%Get the coefficients, with one row per metabolite in mets
nRxns=numel(rxns.rxns);
if isfield(rxns,'equations')
    equations=convertCharArray(rxns.equations);
    if numel(equations)~=nRxns
        error('RAVEN:badInput','rxnsToAdd.equations must have the same number of elements as rxnsToAdd.rxns');
    end
    [S, mets, hasRepeats, reversible]=constructS(equations);
elseif isfield(rxns,'mets') && isfield(rxns,'stoichCoeffs')
    [S, mets, hasRepeats]=readCoefficients(rxns.mets,rxns.stoichCoeffs,nRxns);
    if ~isnumeric(rxns.lb) || numel(rxns.lb)~=nRxns
        error('RAVEN:badInput','rxnsToAdd.lb must be a vector with the same number of elements as rxnsToAdd.rxns');
    end
    reversible=rxns.lb(:)<0;
    if isfield(rxns,'ub')
        reversible=reversible & rxns.ub(:)>0;
    end
else
    error('RAVEN:badInput','Either "equations" or "mets"+"stoichCoeffs" are required fields in rxnsToAdd');
end
if any(hasRepeats)
    EM='The following equations have one or more metabolites both as substrate and product. Only the net equations will be added:';
    warning('RAVEN:warning', '%s', ravenList(EM, rxns.rxns(hasRepeats)));
end

%Match the metabolites to the model
names=mets(:);
comps=repmat({compartment},numel(mets),1);
if eqnType==3
    [names,comps]=splitCompartment(names,model.comps);
end
if eqnType==1
    [found,index]=ismember(names,model.mets);
else
    [found,index]=ismember(strcat(names,'***',comps),strcat(model.metNames,'***',model.comps(model.metComps)));
end
if ~all(found)
    if ~allowNewMets
        fieldNames={'mets','metNames','metNames'};
        EM=['One or more equations contain metabolites that are not in model.' fieldNames{eqnType} '. Set allowNewMets to true to allow this function to add metabolites or use addMets to add them before calling this function'];
        if eqnType==1
            EM=[EM '. Are you sure that eqnType=1?'];
        end
        error('RAVEN:badInput', '%s', EM);
    end
    metsToAdd.metNames=names(~found);
    if eqnType==1
        metsToAdd.mets=names(~found);
    end
    metsToAdd.compartments=comps(~found);
    index(~found)=numel(model.mets)+(1:nnz(~found));
    model=addMets(model,metsToAdd,true,prefix);
end
[row,column,coefficient]=find(S);
index=index(:);
S=sparse(index(row(:)),column(:),coefficient(:),numel(model.mets),nRxns);
end

function [S,mets,hasRepeats]=readCoefficients(metLists,coeffLists,nRxns)
%One reaction can be given as a plain list of metabolites and a vector
if ischar(metLists) || isstring(metLists) || (iscell(metLists) && all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)),metLists(:))))
    metLists={metLists};
end
if isnumeric(coeffLists)
    coeffLists={coeffLists};
end
if ~iscell(metLists) || ~iscell(coeffLists) || numel(metLists)~=nRxns || numel(coeffLists)~=nRxns
    error('RAVEN:badInput','rxnsToAdd.mets and rxnsToAdd.stoichCoeffs must have the same number of elements as rxnsToAdd.rxns');
end
metLists=metLists(:);
isEmpty=cellfun(@isempty,metLists);
metLists(isEmpty)={cell(0,1)};
metLists(~isEmpty)=cellfun(@(x) reshape(convertCharArray(x),[],1),metLists(~isEmpty),'UniformOutput',false);
coeffLists=cellfun(@(x) full(double(x(:))),coeffLists(:),'UniformOutput',false);
nPerRxn=cellfun(@numel,metLists);
if ~isequal(nPerRxn,cellfun(@numel,coeffLists))
    error('RAVEN:badInput','Each reaction must have the same number of elements in rxnsToAdd.mets and rxnsToAdd.stoichCoeffs');
end
column=reshape(repelem((1:nRxns)',nPerRxn),[],1);
coefficients=vertcat(zeros(0,1),coeffLists{:});
names=vertcat(cell(0,1),metLists{:});
used=coefficients~=0;
[mets,~,row]=unique(strtrim(names(used)));
S=sparse(row(:),column(used),coefficients(used),numel(mets),nRxns);
hasRepeats=full(any(sparse(row(:),column(used),1,numel(mets),nRxns)>1,1))';
end

function [names,comps]=splitCompartment(mets,modelComps)
%Split metNames[comps]. The name can contain brackets as well
names=mets;
comps=mets;
for i=1:numel(mets)
    starts=find(mets{i}=='[',1,'last');
    if isempty(starts) || mets{i}(end)~=']'
        error('RAVEN:badInput', '%s', ['The metabolite ' mets{i} ' is not correctly formatted for eqnType=3']);
    end
    names{i}=mets{i}(1:starts-1);
    comps{i}=mets{i}(starts+1:end-1);
    if ~ismember(comps{i},modelComps)
        error('RAVEN:badInput', '%s', ['The metabolite ' mets{i} ' has a compartment that is not in model.comps']);
    end
end
end
