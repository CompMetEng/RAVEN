function [model,report]=mapKEGGToModel(model,varargin)
% mapKEGGToModel  Rewrite KEGG reactions with the metabolites of a model.
%
% Reactions from KEGG, for example those of getKEGGModelForOrganism, use the
% compound ids and names of KEGG. The function finds the metabolite of the
% model that is the same compound and puts it in the place of the KEGG
% metabolite, so that the KEGG reactions are connected to the rest of the
% model. KEGG reactions that the model has already are removed.
%
% A metabolite is a KEGG metabolite if its id is a KEGG id (C, D or G and five
% digits, with or without a suffix for the compartment). The others are the
% metabolites of the model. If more than half of the metabolites of model have
% KEGG ids and keggModel is given, only those of keggModel are KEGG metabolites.
% A KEGG reaction is one with KEGG metabolites. A pair is the same compound according to the KEGG
% ids in metMiriams, the MetaNetX entry, the structure and the name. Pairs with
% different formulas are not replaced. A KEGG metabolite that is left and has the
% name of another metabolite gets its KEGG id added to the name.
%
% Parameters
% ----------
% model : struct
%     a model structure. It has the KEGG reactions already, or they are given
%     with keggModel.
%
% Name-Value Arguments
% --------------------
% keggModel : struct
%     a model with KEGG ids that is added to model first (default []).
% comp : char or cell
%     where to place the KEGG reactions:
%
%     - char : id of the compartment for KEGG reactions without compartment
%       information, see Notes (default 'c' if the model has it, otherwise
%       the compartment with most metabolites).
%     - cell : compartment ids or names of the KEGG reactions in the first
%       column, and the ids of the same compartments in the model in the
%       second. It is needed if ids and names differ.
% pairs : cell
%     pairs that are used as given, also if their formulas differ, with a KEGG
%     id in the first column and a metabolite name of the model in the second.
%     An empty name keeps the KEGG metabolite (default {}). They take precedence
%     over decisionFile.
% decisionFile : char
%     file with earlier decisions, as saved by the review page (default '').
%     Decisions of assignMetaNetXIDs can be in the same file.
% reviewFile : char
%     .html file to write the review page to (default '', no page). The page
%     shows the KEGG metabolites with the status open.
% removeDuplicates : char
%     which KEGG reactions to remove because the model has their equation:
%
%     - 'auto' : a KEGG reaction with compartment information if the model has
%       it in the same compartment, and one without if the model has it in
%       any compartment (default).
%     - 'comp' : those that the model has in the same compartment.
%     - 'model' : those that the model has in any compartment.
%     - 'none' : remove none.
% balanceProtons : logical
%     add H+ to KEGG reactions in which only hydrogen and charge are
%     unbalanced, by the same number, after the replacement (default true).
% annotate : logical
%     add the KEGG ids to metMiriams and rxnMiriams of the metabolites and
%     reactions of the model that have none (default true).
% mnxref : char or struct
%     the MNXref release, or a reference of loadMNXref (default '4.5').
%
% Returns
% -------
% model : struct
%     the model with the KEGG reactions in its own metabolites.
% report : struct
%     with the fields:
%
%     - mets : table with one row per KEGG metabolite: its status, the
%       metabolite of the model, the evidence, and the candidates if none was
%       chosen. isAdded is true if the model had the compound in other
%       compartments only, so that it was added to this one.
%     - rxns : table with one row per KEGG reaction: its status, matching
%       reactions of the model, the KEGG metabolites that are left (unmapped),
%       the compartments in which the model has all its metabolites, whether
%       it came with compartment information (hasCompartment), the elemental
%       balance, the equation, the grRule, the genes of a duplicate that the
%       matching reactions of the model lack (missingGenes) and whether it was
%       removed.
%     - ignoredDecisions : decisions about KEGG metabolites that do not apply to
%       the model.
%
% Notes
% -----
% A KEGG reaction has compartment information if its metabolites are in
% compartments of the model: those with the same id, with the same name, or with
% an id that is the name in the KEGG model, or those that comp gives. The
% compartment 's' without name of getKEGGModelForOrganism, and a single
% compartment that the model does not have, are no information. The function
% stops if there are several compartments and the model lacks one of them,
% unless comp says where they belong.
%
% The status of a metabolite is mapped, open (candidates exist, but the
% evidence is not sufficient or contradicts itself) or not in model. The
% status of a reaction is:
%
% - duplicate : the model has this equation; detail says in which compartment.
% - mapped : all metabolites are metabolites of the model. If the model has the
%   equation in another compartment only, and that does not count, detail
%   says so.
% - partly mapped : some KEGG metabolites are left.
% - empty : its KEGG metabolites are one metabolite in the model. The reaction
%   is removed.
%
% The direction and H+ are not compared when looking for duplicates. The gene
% rule of a removed duplicate is in report.rxns only; missingGenes shows which
% duplicates have genes that could be added to the model.
%
% KEGG reactions with a polymer on both sides, such as glycogen, lose the polymer
% in a KEGG model and are then unbalanced. The option keepUndefinedStoich of
% getKEGGModelForOrganism leaves them out.
%
% keggModel is added with mergeModels, which adds the fields metFrom, rxnFrom and
% geneFrom, and writes all gene rules in the standard form.
%
% Examples
% --------
%     keggModel = getKEGGModelForOrganism('sce');
%     [model, report] = mapKEGGToModel(model, 'keggModel', keggModel, 'comp', 'c');
%     model = mapKEGGToModel(model, 'keggModel', keggModel, ...
%         'pairs', {'C00031', 'D-glucose'; 'C00288', ''});
%     mapKEGGToModel(model, 'keggModel', keggModel, 'reviewFile', 'kegg.html');
%     model = mapKEGGToModel(model, 'keggModel', localisedKeggModel, ...
%         'comp', {'Cytosol', 'c'; 'Mitochondria', 'm'});
%
% See also
% --------
% assignMetaNetXIDs, getKEGGModelForOrganism, mergeModels, replaceMets

p=parseRAVENargs(varargin, {'keggModel',[]; 'comp',''; 'pairs',{}; 'removeDuplicates','auto'; ...
    'balanceProtons',true; 'annotate',true; 'mnxref','4.5'; 'decisionFile',''; 'reviewFile',''});
removeDuplicates=char(p.removeDuplicates);
if ~ismember(removeDuplicates,{'auto','comp','model','none'})
    error('RAVEN:mapKEGGToModel:options','removeDuplicates must be ''auto'', ''comp'', ''model'' or ''none''.')
end
ref=p.mnxref;
if ~isstruct(ref)
    ref=loadMNXref('version',ref);
end

%One model, in which the KEGG metabolites are in the compartments of the others
keggId=readKEGGids(model.mets);
usesKEGG=~isempty(p.keggModel) && mean(keggId~="")>0.5;
if usesKEGG
    keggId(:)="";
end
isKEGG=keggId~="";
nMets=numel(model.mets);
ownComps=unique(model.metComps(~isKEGG));
[comp,compPairs]=readCompOption(model,p.comp,~isKEGG);
if isempty(p.keggModel)
    [model.metComps(isKEGG),isPlaced]=placeCompartments(model,model.metComps(isKEGG),model,ownComps,comp,compPairs);
else
    %The option comp is about keggModel
    [model.metComps(isKEGG),isPlaced]=placeCompartments(model,model.metComps(isKEGG),model,ownComps,comp,["" ""]);
end
unplaced=string(model.mets(isKEGG)); %metabolites without compartment information
unplaced=unplaced(~isPlaced);
nBefore=numel(model.rxns);
if ~isempty(p.keggModel)
    [model,added]=addKEGGModel(model,p.keggModel,comp,compPairs,ownComps,usesKEGG);
    unplaced=[unplaced;added];
    keggId=readKEGGids(model.mets);
    if usesKEGG
        keggId(1:nMets)="";
    end
    isKEGG=keggId~="";
end
if ~any(isKEGG)
    error('RAVEN:mapKEGGToModel:noKEGG','The model has no metabolites with KEGG ids. Give the KEGG-based model with ''keggModel''.')
elseif all(isKEGG)
    error('RAVEN:mapKEGGToModel:onlyKEGG','All metabolites of the model have KEGG ids, there is no other metabolite to map them to.')
end
if isempty(unplaced) && any(compPairs(:,1)=="")
    warning('RAVEN:mapKEGGToModel:compartment','The compartment ''%s'' is not used, as all KEGG metabolites are in compartments of the model.',comp)
end
%A reaction with a KEGG id but without KEGG metabolites belongs to the model
isKEGGrxn=full(any(model.S(isKEGG,:)~=0,1))';
isKEGGrxn(nBefore+1:end)=true;

%The compounds of the model, with their MetaNetX entries, and those of KEGG
[own,ownRxns]=collectMNXinput(partOfModel(model,~isKEGG,~isKEGGrxn),ref);
nOwn=numel(own.name);
own.fixed=zeros(nOwn,1);
own.rejected=repmat({zeros(0,1)},nOwn,1);
result=decideMNXids(own,ownRxns,ref,false);
[ids,~,keggOfMet]=unique(keggId(isKEGG));
kegg=collectKEGG(model,find(isKEGG),keggOfMet,ids,ref);
decisions=table();
if strlength(string(p.decisionFile))>0
    decisions=readMNXdecisions(char(p.decisionFile));
end
[decided,rejected,report.ignoredDecisions]=applyDecisions(decisions,kegg,own);
[pairs,options,status]=pairCompounds(kegg,own,result,model,isKEGG,isKEGGrxn,[decided;string(reshape(p.pairs,[],2))],rejected,ref);
if strlength(string(p.reviewFile))>0
    cards=keggCards(kegg,own,status,options,model,isKEGG,isKEGGrxn,ref);
    writeReviewPage(char(p.reviewFile),model,cards,decisions,ref);
end

%Replace the metabolites
ownOfMet=zeros(numel(model.mets),1); %compound of the model per metabolite
ownOfMet(~isKEGG)=own.ofMet;
rowsKEGG=find(isKEGG);
mets=table(string(model.mets(rowsKEGG)),ids(keggOfMet),string(model.metNames(rowsKEGG)),string(reshape(model.comps(model.metComps(rowsKEGG)),[],1)), ...
    status.status(keggOfMet),repmat("",numel(rowsKEGG),1),repmat("",numel(rowsKEGG),1),false(numel(rowsKEGG),1),status.evidence(keggOfMet), ...
    options(keggOfMet),full(sum(model.S(rowsKEGG,:)~=0,2)), ...
    'VariableNames',{'id','keggId','name','compartment','status','modelMet','modelName','isAdded','evidence','candidates','nReactions'});
target=(1:numel(model.mets))';
for i=1:numel(rowsKEGG)
    compound=pairs(keggOfMet(i));
    if compound==0
        continue
    end
    row=find(ownOfMet==compound & model.metComps(:)==model.metComps(rowsKEGG(i)),1);
    if isempty(row)
        %The compound is new in this compartment: the row of the KEGG metabolite
        %becomes that of the model metabolite
        row=rowsKEGG(i);
        model=copyMetabolite(model,find(ownOfMet==compound,1),row);
        ownOfMet(row)=compound;
    end
    target(rowsKEGG(i))=row;
    mets.modelName(i)=model.metNames{row};
end
hasCompartment=~full(any(model.S(ismember(string(model.mets),unplaced),:)~=0,1))';
[row,column,coefficient]=find(model.S);
model.S=sparse(target(row),column,coefficient,numel(model.mets),numel(model.rxns));
model.S(abs(model.S)<1e-9)=0;
isUnmapped=isKEGG & ownOfMet==0 & target==(1:numel(target))';
[~,~,name]=unique(string(model.metNames(:)));
nWithName=accumarray(name,double(isUnmapped)+2*(ownOfMet>0));
isTaken=isUnmapped & nWithName(name)>1;
model.metNames(isTaken)=cellstr(string(model.metNames(isTaken))+" ("+keggId(isTaken)+")");
if p.annotate
    model=addIds(model,'met',ownOfMet,pairs,ids,["kegg.compound" "kegg.drug" "kegg.glycan"]);
end

%Reactions
isProton=result.entry==find(ref.chem.id=="MNXM1") & result.written;
keggRxns=find(isKEGGrxn);
balance=repmat("unknown",numel(keggRxns),1);
[model,ownOfMet,balance]=balanceReactions(model,ownOfMet,keggRxns,balance,find(isProton,1),p.balanceProtons);
hasCompartment=hasCompartment(keggRxns);
anyCompartment=strcmp(removeDuplicates,'model') | (~hasCompartment & ~strcmp(removeDuplicates,'comp'));
[model,rxns]=compareReactions(model,ownOfMet,keggRxns,keggRxns>nBefore,anyCompartment,isProton,result,ref,p.annotate);
rxns.hasCompartment=hasCompartment;
rxns.balance=balance;
rxns.equation=string(constructEquations(model,'rxns',model.rxns(keggRxns)));
rxns.grRule=repmat("",numel(keggRxns),1);
if isfield(model,'grRules')
    rxns.grRule=string(model.grRules(keggRxns));
end
rxns.missingGenes=genesNotInMatches(model,keggRxns,rxns);
toRemove=rxns.status=="empty" | (rxns.status=="duplicate" & ~strcmp(removeDuplicates,'none'));
rxns.isRemoved=toRemove;
model=removeRxnsAndGenes(model,keggRxns(toRemove));

%Remove the rows that were merged, and those that only removed reactions used
isAdded=ownOfMet>0;
isAdded(~isKEGG)=false;
isUnused=(isAdded | [isKEGG;false(numel(model.mets)-numel(isKEGG),1)]) & ~full(any(model.S~=0,2));
model=nameAddedMetabolites(model,ownOfMet,isAdded & ~isUnused);
for i=find(pairs(keggOfMet)>0)'
    row=target(rowsKEGG(i));
    if isUnused(row)
        row=find(ownOfMet==pairs(keggOfMet(i)) & ~isUnused,1);
    end
    mets.isAdded(i)=isAdded(row);
    mets.modelMet(i)=model.mets{row};
end
model=removeMets(model,isUnused,'removeUnusedComps',true);
report.mets=mets;
report.rxns=movevars(rxns,'balance','Before','equation');

printCounts('KEGG metabolites',mets.status);
printCounts('KEGG reactions',rxns.status);
end

function ids=readKEGGids(mets)
%The KEGG id in each metabolite id, or "" if it has none
tokens=regexp(cellstr(mets(:)),'^([CDG]\d{5})(?:$|[^0-9A-Za-z])','tokens','once');
isFound=~cellfun(@isempty,tokens);
ids=strings(numel(tokens),1);
ids(isFound)=string(vertcat(tokens{isFound}));
end

function [comp,compPairs]=readCompOption(model,option,isOwn)
%comp is the compartment for KEGG reactions without compartment information.
%compPairs has the given pairs, or one with an empty first element if one
%compartment was given for all that the model does not have
comp='c';
if ~any(strcmp(model.comps,comp)) && any(isOwn)
    comp=model.comps{mode(model.metComps(isOwn))};
end
compPairs=strings(0,2);
if iscell(option)
    if size(option,2)~=2
        error('RAVEN:mapKEGGToModel:compartment','comp must be a compartment id or a cell array with two columns.')
    end
    compPairs=string(option);
elseif strlength(string(option))>0
    comp=char(option);
    compPairs=["" comp];
end
isMissing=~ismember(compPairs(:,2),string(model.comps));
if any(isMissing)
    error('RAVEN:mapKEGGToModel:compartment','The model has no compartment ''%s''.',strjoin(compPairs(isMissing,2),''', '''))
end
end

function [place,isPlaced]=placeCompartments(source,metComps,model,ownComps,comp,compPairs)
%The compartment of the model for each KEGG metabolite. isPlaced is false if the
%compartment in source is no information; the metabolite is then placed in comp
used=unique(metComps(:));
[ids,names]=compartmentNames(source);
[modelIds,modelNames]=compartmentNames(model);
isPlaceholder=ids=="s" & ismember(lower(names),["" "s" "system"]);
target=zeros(numel(ids),1);
for i=used'
    given=compPairs(compPairs(:,1)~="" & (compPairs(:,1)==ids(i) | compPairs(:,1)==names(i)),2);
    sameId=ownComps(modelIds(ownComps)==ids(i));
    %predictLocalization gives the compartment ids as names
    sameName=ownComps((modelIds(ownComps)==names(i) | lower(modelNames(ownComps))==lower(names(i))) & names(i)~="");
    if ~isempty(given)
        target(i)=find(modelIds==given(1));
    elseif isPlaceholder(i)
        continue
    elseif ~isempty(sameId)
        target(i)=sameId;
    elseif isscalar(sameName)
        target(i)=sameName;
    end
end
isPlaced=reshape(target(metComps(:))>0,[],1);
missing=used(target(used)==0 & ~isPlaceholder(used));
if ~isempty(missing) && ~isscalar(used) && ~any(compPairs(:,1)=="")
    error('RAVEN:mapKEGGToModel:compartment','The model has no compartment for ''%s'' of the KEGG reactions. Give the matching compartments with ''comp''.',strjoin(ids(missing),''', '''))
end
target(target==0)=find(strcmp(model.comps,comp));
place=reshape(target(metComps(:)),[],1);
end

function [ids,names]=compartmentNames(model)
ids=string(model.comps(:));
names=ids;
if isfield(model,'compNames')
    names=string(model.compNames(:));
end
end

function [merged,unplaced]=addKEGGModel(model,keggModel,comp,compPairs,ownComps,usesKEGG)
%Metabolites are matched by id, as equal names are compared later. unplaced has
%the ids of the metabolites without compartment information
[keggModel.metComps,isPlaced]=placeCompartments(keggModel,keggModel.metComps,model,ownComps,comp,compPairs);
keggModel.comps=model.comps;
for field=["compNames" "compOutside" "compMiriams" "rxnComps" "geneComps"]
    if isfield(keggModel,field)
        keggModel=rmfield(keggModel,field);
    end
end
if isfield(model,'compNames')
    keggModel.compNames=model.compNames;
end
%An id that the model has in another compartment is another metabolite
[isShared,position]=ismember(keggModel.mets(:),model.mets(:));
isOther=isShared;
isOther(isShared)=model.metComps(position(isShared))~=keggModel.metComps(isShared);
keggModel.mets(isOther)=strcat(keggModel.mets(isOther),'_',reshape(model.comps(keggModel.metComps(isOther)),[],1));
if usesKEGG
    isShared=ismember(keggModel.mets(:),model.mets(:));
    keggModel.mets(isShared)=strcat(keggModel.mets(isShared),'_KEGG');
end
unplaced=reshape(string(keggModel.mets(~isPlaced)),[],1);
source=model;
for field=["id" "name"]
    if ~isfield(source,field)
        source.(field)='model';
    end
    if ~isfield(keggModel,field)
        keggModel.(field)='KEGG';
    end
end
merged=mergeModels({source,keggModel},'metParam','mets');
for field=["id" "name"]
    if isfield(model,field)
        merged.(field)=model.(field);
    elseif isfield(merged,field)
        merged=rmfield(merged,field);
    end
end
end

function part=partOfModel(model,mets,rxns)
part.mets=model.mets(mets);
part.comps=model.comps;
part.rxns=model.rxns(rxns);
part.S=model.S(mets,rxns);
for field=["metNames" "metComps" "metFormulas" "metCharges" "metMiriams" "inchis"]
    if isfield(model,field)
        part.(field)=model.(field)(mets);
    end
end
for field=["rxnNames" "rxnMiriams" "eccodes" "subSystems"]
    if isfield(model,field)
        part.(field)=model.(field)(rxns);
    end
end
end

function kegg=collectKEGG(model,rows,keggOfMet,ids,ref)
%Names and structures per KEGG id
input=collectMNXinput(partOfModel(model,rows,[]),ref);
kegg.id=ids;
kegg.name=strings(numel(ids),1);
kegg.inchikey=cell(numel(ids),1);
for i=1:numel(ids)
    of=input.ofMet(keggOfMet==i);
    kegg.name(i)=input.name(of(1));
    kegg.inchikey{i}=unique(vertcat(strings(0,1),input.inchikey{of}));
end
types=["C" "kegg.compound:";"D" "kegg.drug:";"G" "kegg.glycan:"];
[~,type]=ismember(extractBefore(ids,2),types(:,1));
kegg.xref=types(type,2)+ids;
end

function [decided,rejected,ignored]=applyDecisions(decisions,kegg,own)
%Pairs of KEGG id and metabolite name from the decision file. An empty name keeps
%the KEGG metabolite; rejected pairs are not used
decided=strings(0,2);
rejected=strings(0,2);
ignored=decisions;
if isempty(decisions)
    return
end
decisions=decisions(decisions.type=="kegg",:);
problem=strings(height(decisions),1);
problem(~ismember(decisions.name,kegg.id))="no metabolite with this KEGG id";
isNamed=ismember(decisions.decision,["accept" "reject"]);
problem(problem=="" & isNamed & ~ismember(decisions.entry,own.label))="the model has no metabolite with this name";
ignored=decisions;
ignored.problem=problem;
ignored=ignored(problem~="",:);
if ~isempty(ignored)
    warning('RAVEN:mapKEGGToModel:decisions','%d of %d decisions do not apply to the model; see report.ignoredDecisions.',height(ignored),height(decisions))
end
decisions=decisions(problem=="",:);
pairs=[decisions.name decisions.entry];
pairs(decisions.decision=="none",2)="";
decided=pairs(ismember(decisions.decision,["accept" "none"]),:);
rejected=pairs(decisions.decision=="reject",:);
end

function [pair,candidates,status]=pairCompounds(kegg,own,result,model,isKEGG,isKEGGrxn,decided,rejected,ref)
%The compound of the model for each KEGG compound, 0 if there is none
nK=numel(kegg.id);
nOwn=numel(own.name);
nE=numel(ref.chem.id);
entries=lookupMNXkeys(kegg.xref,(1:nK)',ref.chemXref,nK,nE);

%Evidence, as matrices of KEGG compounds x compounds of the model
row=repeatRows((1:nOwn)',cellfun(@numel,own.xref));
[isKEGGid,position]=ismember(vertcat(strings(0,1),own.xref{:}),kegg.xref);
annotated=sparse(position(isKEGGid),row(isKEGGid),1,nK,nOwn);
[isKEGGid,position]=ismember(own.name,kegg.id);
annotated=spones(annotated+sparse(position(isKEGGid),find(isKEGGid),1,nK,nOwn));
isChosen=find(result.written & result.entry>0);
sameEntry=spones(entries*sparse(result.entry(isChosen),isChosen,1,nE,nOwn));
row=repeatRows((1:nOwn)',cellfun(@numel,own.inchikey));
ownKeys=vertcat(strings(0,1),own.inchikey{:});
keggRow=repeatRows((1:nK)',cellfun(@numel,kegg.inchikey));
[~,~,group]=unique([extractBefore(vertcat(strings(0,1),kegg.inchikey{:}),26);extractBefore(ownKeys,26)]);
nKeys=max([group;0]);
nKEGGkeys=numel(keggRow);
sameStructure=spones(sparse(keggRow,group(1:nKEGGkeys),1,nK,nKeys)*sparse(group(nKEGGkeys+1:end),row,1,nKeys,nOwn));
[~,~,group]=unique(lower([kegg.name;own.name]));
sameName=spones(sparse(1:nK,group(1:nK),1,nK,max(group))*sparse(group(nK+1:end),1:nOwn,1,max(group),nOwn));
synonym=spones(entries*result.channel{9}');
synonym(sameName>0)=0;

%Score per pair, with the formula of the MNXref entry of the KEGG compound
[k,h]=find(annotated+sameEntry+sameStructure+sameName+synonym);
isRejected=ismember([reshape(kegg.id(k),[],1) reshape(own.label(h),[],1)],rejected,'rows');
[k,h]=deal(k(~isRejected),h(~isRejected));
at=sub2ind([nK nOwn],k,h);
kinds=full([annotated(at) sameEntry(at) sameStructure(at) sameName(at) synonym(at)]);
[formula,hydrogen]=compareFormulas(k,h,entries,own,ref);
score=kinds*[3;3;2;2;1]+(formula>0);
labels=["KEGG id" "MetaNetX entry" "structure" "name" "synonym"];
pair=zeros(nK,1);
status.status=repmat("not in model",nK,1);
status.evidence=strings(nK,1);
candidates=strings(nK,1);
tied=cell(nK,1);
[status.options,status.agrees]=deal(cell(nK,1)); %compounds of the model, and what agrees
for i=unique(k)'
    rows=find(k==i);
    [~,order]=sort(-score(rows));
    rows=rows(order);
    shown=rows(1:min(end,5));
    candidates(i)=strjoin(own.label(h(shown)),"; ");
    status.options{i}=h(shown);
    status.agrees{i}=strings(numel(shown),1);
    for j=1:numel(shown)
        status.agrees{i}(j)=strjoin([labels(kinds(shown(j),:)>0) repmat("formula",1,formula(shown(j))>0)],", ");
    end
    status.status(i)="open";
    isPossible=formula(rows)>=0 & hydrogen(rows)>=0;
    if ~any(isPossible)
        what="formula";
        if formula(rows(1))>=0
            what="hydrogen";
        end
        status.evidence(i)=strjoin(labels(kinds(rows(1),:)>0),", ")+", but the "+what+" differs";
        continue
    end
    rows=rows(isPossible);
    best=rows(score(rows)==score(rows(1)));
    if score(best(1))<3
        status.evidence(i)="only "+strjoin(labels(kinds(best(1),:)>0),", ");
    elseif isscalar(best)
        pair(i)=h(best);
        status.status(i)="mapped";
        status.evidence(i)=strjoin(labels(kinds(best,:)>0),", ");
        candidates(i)="";
    else
        status.evidence(i)="several metabolites fit";
        tied{i}=h(best);
    end
end

%Decided pairs
if ~isempty(decided)
    for i=1:size(decided,1)
        index=find(kegg.id==decided(i,1));
        compound=find(own.label==decided(i,2));
        if isempty(index) || (decided(i,2)~="" && numel(compound)~=1)
            error('RAVEN:mapKEGGToModel:pairs','The pair ''%s'', ''%s'' does not fit the model: the KEGG id or the metabolite name is missing or not unique.',decided(i,1),decided(i,2))
        end
        tied{index}=[];
        status.evidence(index)="decision";
        if decided(i,2)==""
            pair(index)=0; status.status(index)="not in model";
        else
            pair(index)=compound; status.status(index)="mapped";
        end
        candidates(index)="";
    end
end

%Ties: the metabolite with which a KEGG reaction is one of the model
rows=find(isKEGG);
[~,keggOfRow]=ismember(extractBefore(string(model.mets(rows)),7),kegg.id);
keggS=sparse(keggOfRow,1:numel(rows),1,nK,numel(rows))*model.S(rows,:);
ownS=sparse(own.ofMet,1:numel(own.ofMet),1,nOwn,numel(own.ofMet))*model.S(~isKEGG,:);
isSpecial=result.written & ismember(result.entry,find(ismember(ref.chem.id,"MNXM1")));
ownKeysOfRxns=reactionKeys(ownS(:,~isKEGGrxn),isSpecial);
for i=find(~cellfun(@isempty,tied))'
    options=tied{i};
    votes=zeros(numel(options),1);
    for r=find(keggS(i,:))
        [others,~,value]=find(keggS(:,r));
        if any(pair(others(others~=i))==0)
            continue
        end
        for j=1:numel(options)
            pairOf=pair;
            pairOf(i)=options(j);
            column=ownS(:,r)+sparse(pairOf(others),1,value,nOwn,1);
            key=reactionKeys(column,isSpecial);
            votes(j)=votes(j)+(key~="" && ismember(key,ownKeysOfRxns));
        end
    end
    [best,position]=max(votes);
    if best>0 && sum(votes==best)==1
        pair(i)=options(position);
        status.status(i)="mapped";
        rowOf=find(k==i & h==options(position));
        status.evidence(i)=strjoin([labels(kinds(rowOf,:)>0) "reactions"],", ");
        candidates(i)="";
    end
end
end

function cards=keggCards(kegg,own,status,candidates,model,isKEGG,isKEGGrxn,ref)
%One card per open KEGG metabolite, those in most reactions first
open=find(status.status=="open" & candidates~="");
rows=find(isKEGG);
[~,ofRow]=ismember(extractBefore(string(model.mets(rows)),7),kegg.id);
used=sparse(ofRow,1:numel(rows),1,numel(kegg.id),numel(rows))*double(model.S(rows,:)~=0)>0;
ownRows=find(~isKEGG);
ownUsed=sparse(own.ofMet,1:numel(ownRows),1,numel(own.name),numel(ownRows))*double(model.S(ownRows,:)~=0)>0;
ownUsed(:,isKEGGrxn)=false;
nReactions=full(sum(used,2));
[~,order]=sort(-nReactions(open));
cards=cell(numel(open),1);
for i=1:numel(open)
    c=open(order(i));
    [isKnown,position]=ismember(kegg.xref(c),ref.chemXref.key);
    entries=zeros(0,1);
    if isKnown
        entries=ref.chemXref.entry(ref.chemXref.first(position):ref.chemXref.first(position+1)-1);
    end
    card=struct('type','kegg','name',kegg.id(c),'content',kegg.name(c),'formula',strjoin(unique(ref.chem.formula(entries)),", "), ...
        'reason',regexprep(status.evidence(c),"^only .*","weak evidence"),'nReactions',nReactions(c));
    card.reactions=exampleReactions(model,find(used(c,:),3));
    card.entries=cell(numel(status.options{c}),1);
    for j=1:numel(card.entries)
        h=status.options{c}(j);
        card.entries{j}=struct('id',own.label(h),'formula',strjoin(own.formula{h}',", "),'charge',strjoin(string(own.charge{h})',", "), ...
            'evidence',status.agrees{c}(j),'ids',strjoin(sort(own.xref{h})',", "),'nReactions',full(sum(ownUsed(h,:))));
        card.entries{j}.reactions=exampleReactions(model,find(ownUsed(h,:),2));
    end
    cards{i}=card;
end
end

function reactions=exampleReactions(model,rxns)
reactions=cell(numel(rxns),1);
if ~isempty(rxns)
    equations=string(constructEquations(model,'rxns',model.rxns(rxns)));
    for i=1:numel(rxns)
        reactions{i}=struct('id',model.rxns{rxns(i)},'text',equations(i));
    end
end
end

function [formula,hydrogen]=compareFormulas(k,h,entries,own,ref)
%1 agrees, -1 differs and 0 unknown, for the formula without hydrogen and for
%hydrogen minus charge, over all entries of the KEGG compound
formula=zeros(numel(k),1);
hydrogen=zeros(numel(k),1);
[heavy,nH]=deal(cell(numel(own.name),1));
for i=unique(h)'
    [key,n]=formulaKey(own.formula{i});
    [~,heavy{i}]=ismember(key(key~=""),ref.heavyKeys);
    nH{i}=round(reshape(n(key~="")-reshape(own.charge{i},1,[]),[],1));
end
for i=1:numel(k)
    e=find(entries(k(i),:));
    known=ref.chem.heavy(e);
    known=known(known>0);
    if ~isempty(known) && ~isempty(heavy{h(i)})
        formula(i)=2*any(ismember(heavy{h(i)},known))-1;
    end
    value=ref.chem.hMinusCharge(e);
    value=value(~isnan(value));
    if ~isempty(value) && ~isempty(nH{h(i)})
        hydrogen(i)=2*any(ismember(nH{h(i)},round(value)))-1;
    end
end
end

function keys=reactionKeys(S,isLeftOut)
%Text that is equal for reactions with the same equation, without regard to
%the direction and to the size of the coefficients
S(isLeftOut,:)=0;
keys=strings(size(S,2),1);
[row,column,value]=find(S);
[column,row,value]=deal(column(:),row(:),value(:));
used=accumarray(column,1,[size(S,2) 1]);
last=cumsum(used);
for i=find(used)'
    range=last(i)-used(i)+1:last(i);
    keys(i)=strjoin(compose("%d:%.6g",row(range),value(range)/value(range(1))),";");
end
end

function model=copyMetabolite(model,from,to)
%Give metabolite to the properties of metabolite from. It keeps its compartment,
%and gets its id later
fields=ravenModelFields();
fields=string({fields(strcmp({fields.type},'met')).name});
for field=setdiff(fields,["mets" "metComps"])
    if isfield(model,field)
        model.(field)(to)=model.(field)(from);
    end
end
end

function model=nameAddedMetabolites(model,ownOfMet,isAdded)
%Ids for the metabolites that were added to a compartment, in the style of the
%id that the compound has in another compartment
for to=find(isAdded)'
    from=find(ownOfMet==ownOfMet(to) & ~isAdded,1);
    id=model.mets{from};
    oldComp=regexptranslate('escape',model.comps{model.metComps(from)});
    newComp=model.comps{model.metComps(to)};
    prefix=regexp(id,'^(.*\D)\d+$','tokens','once');
    if ~isempty(regexp(id,['[_\[\(\d]' oldComp '[\]\)]?$'],'once'))
        newId=regexprep(id,[oldComp '([\]\)]?)$'],[regexptranslate('escape',newComp) '$1']);
    elseif ~isempty(prefix)
        newId=char(generateNewIds(model,'mets',prefix{1}));
    else
        newId=[id '_' newComp];
    end
    if any(strcmp(model.mets,newId))
        newId=char(generateNewIds(model,'mets',[newId '_']));
    end
    model.mets{to}=newId;
end
end

function [model,ownOfMet,balance]=balanceReactions(model,ownOfMet,rxns,balance,proton,addProtons)
%Elemental balance of the reactions with metabolites of the model only
if ~isfield(model,'metFormulas') || ~isfield(model,'metCharges')
    return
end
[elements,composition,isParsed]=parseFormulas(model.metFormulas,true);
charges=double(model.metCharges(:));
isKnown=ownOfMet>0 & isParsed(:)==1 & ~isnan(charges);
for i=1:numel(rxns)
    mets=find(model.S(:,rxns(i)));
    if isempty(mets) || ~all(isKnown(mets))
        continue
    end
    coefficients=full(model.S(mets,rxns(i)))';
    residual=coefficients*composition(mets,:);
    charge=coefficients*charges(mets);
    isH=strcmp(elements.abbrevs(:)','H');
    isOff=abs(residual)>1e-6;
    nH=sum(residual(isH));
    if ~any(isOff) && abs(charge)<1e-6
        balance(i)="balanced";
    elseif any(isOff & ~isH)
        balance(i)="unbalanced in "+strjoin(string(elements.abbrevs(isOff)),", ");
    elseif abs(nH-charge)<1e-6 && addProtons && ~isempty(proton) && isscalar(unique(model.metComps(mets)))
        [model,ownOfMet,row]=findOrAdd(model,ownOfMet,proton,model.metComps(mets(1)));
        if numel(charges)<row
            charges(row)=1; isKnown(row)=true; composition(row,:)=composition(find(ownOfMet==proton,1),:);
        end
        model.S(row,rxns(i))=model.S(row,rxns(i))-nH;
        balance(i)=sprintf("balanced with %g H+",abs(nH));
    else
        balance(i)="unbalanced in hydrogen or charge";
    end
end
end

function [model,ownOfMet,row]=findOrAdd(model,ownOfMet,compound,comp)
%The metabolite of a compound in a compartment, added if it is missing
row=find(ownOfMet==compound & model.metComps(:)==comp,1);
if ~isempty(row)
    return
end
from=find(ownOfMet==compound,1);
row=numel(model.mets)+1;
reg=ravenModelFields();
for field={reg(strcmp({reg.type},'met')).name}
    if isfield(model,field{1})
        model.(field{1})(row,1)=model.(field{1})(from);
    end
end
model.mets{row}=sprintf('added metabolite %d',row);
model.metComps(row)=comp;
model.S(row,:)=0;
if isfield(model,'b')
    model.b(row,:)=0;
end
model=copyMetabolite(model,from,row);
ownOfMet(row,1)=compound;
end

function [model,rxns]=compareReactions(model,ownOfMet,keggRxns,isNew,anyCompartment,isProton,result,ref,annotate)
%Look for the equations of the KEGG reactions among those of the model.
%isNew tells per KEGG reaction whether it comes from keggModel, and
%anyCompartment whether another compartment counts
n=numel(keggRxns);
isOwnRxn=true(numel(model.rxns),1);
isOwnRxn(keggRxns)=false;
ownRxns=find(isOwnRxn);
nOwn=numel(result.entry);
protonRows=ownOfMet>0;
protonRows(protonRows)=isProton(ownOfMet(protonRows));
keys=reactionKeys(model.S,protonRows);
isMapped=ownOfMet>0;
byCompound=sparse(ownOfMet(isMapped),find(isMapped),1,nOwn,numel(model.mets))*model.S;
compoundKeys=reactionKeys(byCompound,isProton);
hasKEGG=full(any(model.S(~isMapped,:)~=0,1))';

keggId=regexp(model.rxns(keggRxns),'^R\d{5}','match','once');
annotated=repmat({''},numel(model.rxns),1);
if isfield(model,'rxnMiriams')
    annotated=extractMiriam(model.rxnMiriams,'kegg.reaction');
end
[isKnown,position]=ismember("kegg.reaction:"+string(keggId),ref.rxnXref.key);
matching=result.rxn.match;
matching(~result.rxn.written)={zeros(0,1)};
entryOfOwn=zeros(numel(ownRxns),1);
hasOne=cellfun(@numel,matching)==1;
entryOfOwn(hasOne)=vertcat(matching{hasOne});

status=repmat("mapped",n,1);
[matches,detail,unmapped,compartments]=deal(strings(n,1));
for i=1:n
    r=keggRxns(i);
    mets=find(model.S(:,r));
    if isempty(mets) || keys(r)==""
        status(i)="empty";
        continue
    end
    earlier=keggRxns(~isNew);
    earlier=earlier(isNew(i) & keys(earlier)==keys(r));
    if hasKEGG(r) && ~isempty(earlier)
        status(i)="duplicate";
        detail(i)="same equation";
        matches(i)=strjoin(string(model.rxns(earlier)),"; ");
    elseif hasKEGG(r)
        status(i)="partly mapped";
        unmapped(i)=strjoin(string(model.metNames(mets(ownOfMet(mets)==0))),"; ");
    else
        same=ownRxns(keys(ownRxns)==keys(r));
        elsewhere=ownRxns(compoundKeys(ownRxns)==compoundKeys(r) & compoundKeys(r)~=""); %"" for transport
        if ~isempty(same)
            status(i)="duplicate";
            detail(i)="same equation";
            matches(i)=strjoin(string(model.rxns(same)),"; ");
        elseif ~isempty(elsewhere)
            if anyCompartment(i)
                status(i)="duplicate";
            end
            detail(i)="same equation in another compartment";
            matches(i)=strjoin(string(model.rxns(elsewhere)),"; ");
        end
        same=[same;elsewhere];
        if annotate && ~isempty(same) && ~isempty(keggId{i}) && isempty(annotated{same(1)})
            model=editMiriam(model,'rxn',same(1),'kegg.reaction',keggId(i),'fill');
            annotated{same(1)}=keggId{i};
        end
        twin=keggRxns([1:i-1 i+1:n]);
        twin=twin(keys(twin)==keys(r) & ~hasKEGG(twin));
        if isempty(same) && ~isempty(twin)
            detail(i)="same equation as another KEGG reaction";
            matches(i)=strjoin(string(model.rxns(twin)),"; ");
        end
        %Compartments in which the model has all metabolites
        used=unique(ownOfMet(mets));
        used=used(~isProton(used));
        places=true(1,numel(model.comps));
        for c=used'
            places=places & ismember(1:numel(places),model.metComps(ownOfMet==c));
        end
        compartments(i)=strjoin(string(reshape(model.comps(places),1,[])),"; ");
    end
    if matches(i)=="" && ~isempty(keggId{i})
        isRelated=contains(annotated(ownRxns),keggId{i});
        if isKnown(i)
            entries=ref.rxnXref.entry(ref.rxnXref.first(position(i)):ref.rxnXref.first(position(i)+1)-1);
            isRelated=isRelated | ismember(entryOfOwn,entries);
        end
        if any(isRelated)
            detail(i)="same KEGG id or MetaNetX entry, another equation";
            matches(i)=strjoin(string(model.rxns(ownRxns(isRelated))),"; ");
        end
    end
end
names=repmat("",n,1);
if isfield(model,'rxnNames')
    names=string(model.rxnNames(keggRxns));
end
rxns=table(string(model.rxns(keggRxns)),names,status,detail,matches,unmapped,compartments,'VariableNames', ...
    {'id','name','status','detail','matches','unmapped','compartments'});
end

function model=addIds(model,type,ownOfMet,pairs,ids,names)
%Add the KEGG ids to the metabolites of the model that have none
prefixes=["C" "D" "G"];
present=repmat({''},numel(model.mets),1);
if isfield(model,'metMiriams')
    present=extractMiriam(model.metMiriams,cellstr(names));
    present=strcat(present(:,1),present(:,2),present(:,3));
end
for i=1:3
    isType=pairs>0 & extractBefore(ids,2)==prefixes(i);
    [compounds,first]=unique(pairs(isType));
    idOf=ids(isType);
    [isFound,position]=ismember(ownOfMet,compounds);
    rows=find(isFound & cellfun(@isempty,present));
    if ~isempty(rows)
        model=editMiriam(model,type,rows,names(i),cellstr(idOf(first(position(rows)))),'fill');
        present(rows)={'added'};
    end
end
end

function missing=genesNotInMatches(model,keggRxns,rxns)
%Per duplicate the genes that none of its matching reactions has
missing=repmat("",numel(keggRxns),1);
if ~isfield(model,'rxnGeneMat') || ~isfield(model,'genes')
    return
end
genes=string(model.genes(:));
ids=string(model.rxns(:));
for i=find(rxns.status=="duplicate")'
    hasGene=any(model.rxnGeneMat(ismember(ids,split(rxns.matches(i),"; ")),:),1);
    missing(i)=strjoin(genes(model.rxnGeneMat(keggRxns(i),:)~=0 & ~hasGene),"; ");
end
end

function model=removeRxnsAndGenes(model,rxns)
%Remove reactions, and the genes that only they use
genes=false(0,1);
if isfield(model,'rxnGeneMat')
    genes=full(any(model.rxnGeneMat(rxns,:),1))';
end
model=removeReactions(model,model.rxns(rxns));
if any(genes)
    isUnused=genes & ~full(any(model.rxnGeneMat,1))';
    reg=ravenModelFields();
    for field={reg(strcmp({reg.type},'gene')).name}
        if isfield(model,field{1})
            model.(field{1})(isUnused)=[];
        end
    end
    model.rxnGeneMat(:,isUnused)=[];
end
end

function printCounts(label,status)
[group,name]=findgroups(status);
fprintf('%s: %s\n',label,strjoin(compose("%d %s",accumarray(group,1),name),", "));
end
