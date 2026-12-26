function [model,report]=assignMetaNetXIDs(model,varargin)
% assignMetaNetXIDs  Assign and check the MetaNetX ids of a model.
%
% The function chooses a MetaNetX entry for each metabolite and reaction of
% the model and compares it with the id that the model has. By default it only
% reports the result; the options write and update change the model.
%
% The entry of a metabolite follows from its name, formula, structure and
% database identifiers. The ids of the metabolites count as identifiers if at
% least half of them are ids of BiGG, SEED, MetaCyc or KEGG. Reactions are compared with those of MNXref over all
% entries that fit their metabolites, and the matches in turn count as
% evidence for the metabolites. An entry is chosen if two kinds of evidence
% agree, or one kind and a reaction, and the formula is the same. The
% identifiers of all databases together are one kind. Other metabolites and
% reactions stay open for a decision by the user.
%
% Parameters
% ----------
% model : struct
%     a model structure. Metabolites with the same name in different
%     compartments get the same id.
%
% Name-Value Arguments
% --------------------
% write : logical
%     write the ids of metabolites and reactions that have none, replace
%     deprecated ids by their successors, and apply decisions. A decision
%     that no entry fits removes the id (default false).
% update : logical
%     together with write, also replace ids that disagree with the chosen
%     entry (default false). Replacement by another compound or reaction needs
%     an accepted decision in addition.
% directions : logical
%     also choose an entry for a metabolite if its name and two other
%     directions of evidence agree on it (identifiers, structure, reactions,
%     enzymes or pathways) and none points to another entry (default true).
%     If false, these entries are only proposed.
% decisionFile : char
%     file with earlier decisions, as saved by the review page (default '').
% reviewFile : char
%     .html file to write the review page to (default '', no page). The page
%     shows everything that needs a decision and works without a server.
% reportFile : char
%     name for two .tsv files with the report, to which '_mets' and '_rxns'
%     are added (default '', no files). A third file, '_modelChanges', is
%     written if report.modelChanges has rows.
% mnxref : char or struct
%     the MNXref release, or a reference of loadMNXref (default '4.5').
%
% Returns
% -------
% model : struct
%     the model, with metMiriams and rxnMiriams changed if write is true.
% report : struct
%     with the fields:
%
%     - mets, rxns : tables with one row per metabolite and reaction. They hold
%       the present id (current) and its state, the chosen entry (proposed),
%       the status, a detail, the evidence, up to five candidates and the id
%       after the call (newId). needsDecision marks the rows that the review
%       page shows.
%     - summary : table with the number of rows per type and status.
%     - ignoredDecisions : decisions that do not apply to the model.
%     - modelChanges : applied decisions that are marked with 'The model should
%       change' on the review page, with their notes.
%
% Notes
% -----
% The status is one of:
%
% - confirmed : the id is the chosen entry.
% - new : the model has no id.
% - update : the id is deprecated, and the chosen entry is a successor.
% - replace : the id differs from the chosen entry; detail says how.
% - keep : the id differs, but fits equally well or is more specific.
% - open : no entry could be chosen; detail says why.
% - none : a decision says that no entry fits.
% - not eligible : exchange reactions, pseudoreactions and reactions with more
%   than 25 participants, which have no counterpart in MNXref.
%
% A decision states which entry the model describes now: for a reaction the
% entry with its equation, for a metabolite the entry that its name and
% reactions describe. If the model should describe something else, the model is
% changed first. A decision holds for the name and formula of the metabolite or
% the equation of the reaction. It is ignored, and listed in the report, when
% these have changed, but not when only genes, EC numbers or other identifiers
% have changed. H+ and water have fixed entries, for which
% decisions are ignored too.
%
% Examples
% --------
%     [~, report] = assignMetaNetXIDs(model);
%     assignMetaNetXIDs(model, 'reviewFile', 'metanetx_review.html');
%     model = assignMetaNetXIDs(model, 'write', true, 'update', true, ...
%         'decisionFile', 'metanetx_decisions.tsv');
%
% See also
% --------
% loadMNXref, mapIDsViaMNXref, editMiriam

p=parseRAVENargs(varargin, {'write',false; 'update',false; 'directions',true; 'decisionFile',''; ...
    'reviewFile',''; 'reportFile',''; 'mnxref','4.5'});
if p.update && ~p.write
    error('RAVEN:assignMetaNetXIDs:options','The option ''update'' has an effect only together with ''write''.')
end
[decisionFile,reviewFile,reportFile]=deal(char(p.decisionFile),char(p.reviewFile),char(p.reportFile));
ref=p.mnxref;
if ~isstruct(ref)
    ref=loadMNXref('version',ref);
end

[compounds,rxns]=collectMNXinput(model,ref);
equations=strings(0,1);
decisions=table();
isOwn=true(0,1);
if ~isempty(decisionFile)
    decisions=readMNXdecisions(decisionFile);
    isOwn=decisions.type~="kegg"; %the others are for mapKEGGToModel
end
if ~isempty(decisions) || ~isempty(reviewFile)
    equations=string(constructEquations(model,'sortMetNames',true,'useRevField',false));
    equations=regexprep(regexprep(equations,' <?=> ',' = '),'[\t\r\n]+',' ');
end
[compounds,rxnDecision,ignored,modelChanges]=applyDecisions(compounds,model,equations,decisions(isOwn,:),ref);
result=decideMNXids(compounds,rxns,ref,p.directions);
result.rxn=applyReactionDecisions(result.rxn,rxnDecision);
[mets,rxnTable]=statusOfMNXids(model,compounds,rxns,result,ref);

%Ids after the call
mets.newId=newIds(mets,p.write,p.update);
rxnTable.newId=newIds(rxnTable,p.write,p.update);
mets.needsDecision=(mets.status=="open" & mets.candidates~="") | mets.isRisky;
rxnTable.needsDecision=(rxnTable.status=="open" & rxnTable.candidates~="" & ~contains(rxnTable.detail,"waits for")) | rxnTable.isRisky;
if p.write
    model=writeIds(model,'met','metanetx.chemical',mets);
    model=writeIds(model,'rxn','metanetx.reaction',rxnTable);
end

report.mets=removevars(mets,{'compound','isRisky','isAccepted'});
report.rxns=removevars(rxnTable,{'isRisky','isAccepted'});
report.summary=[countStatus("metabolites",mets);countStatus("reactions",rxnTable)];
report.ignoredDecisions=ignored;
report.modelChanges=modelChanges;
printSummary(report,p.write,mets,rxnTable);
if ~isempty(reportFile)
    base=regexprep(reportFile,'\.(tsv|txt|csv)$','');
    writetable(report.mets,[base '_mets.tsv'],'FileType','text','Delimiter','\t');
    writetable(report.rxns,[base '_rxns.tsv'],'FileType','text','Delimiter','\t');
    if ~isempty(modelChanges)
        writetable(modelChanges,[base '_modelChanges.tsv'],'FileType','text','Delimiter','\t');
    end
end
if ~isempty(reviewFile)
    writeMNXreview(reviewFile,model,compounds,equations,result,mets,rxnTable,decisions,ref);
end
end

function [compounds,rxnDecision,ignored,modelChanges]=applyDecisions(compounds,model,equations,decisions,ref)
%Translate the decisions to indexes of entries. rxnDecision has the fields
%fixed and rejected, with the same meaning as in compounds
nC=numel(compounds.name);
nR=numel(model.rxns);
compounds.fixed=zeros(nC,1);
compounds.rejected=repmat({zeros(0,1)},nC,1);
rxnDecision.fixed=zeros(nR,1);
rxnDecision.rejected=repmat({zeros(0,1)},nR,1);
ignored=decisions;
modelChanges=decisions;
if isempty(decisions)
    return
end
problem=strings(height(decisions),1);
[isProton,isWater]=specialCompounds(compounds);
isSpecial=isProton | isWater;
for i=1:height(decisions)
    d=decisions(i,:);
    if d.type=="met"
        object=find(compounds.label==d.name);
        content=string(arrayfun(@(k) strjoin(compounds.formula{k}',"|"),object)); %string for an empty object also
        entry=currentEntry(d.entry,ref.chem.id,ref.chemDepr);
        missing="no metabolite with this name";
    else
        object=find(string(model.rxns(:))==d.name);
        content=equations(object);
        entry=currentEntry(d.entry,ref.rxn.id,ref.rxnDepr);
        missing="no reaction with this id";
    end
    fits=content==d.content;
    if isempty(object)
        problem(i)=missing;
    elseif ~any(fits)
        problem(i)="the formula or equation has changed";
    elseif d.type=="met" && any(isSpecial(object))
        problem(i)="H+ and water have a fixed entry";
    elseif entry==0 && ismember(d.decision,["accept" "reject"])
        problem(i)="the entry is not in this MNXref release";
    elseif d.decision~="defer"
        for k=object(fits)'
            if d.type=="met"
                [compounds.fixed(k),compounds.rejected{k}]=addDecision(compounds.fixed(k),compounds.rejected{k},d.decision,entry);
            else
                [rxnDecision.fixed(k),rxnDecision.rejected{k}]=addDecision(rxnDecision.fixed(k),rxnDecision.rejected{k},d.decision,entry);
            end
        end
    end
end
modelChanges=decisions(problem=="" & decisions.modelChange~="",["type" "name" "content" "entry" "decision" "note"]);
ignored.problem=problem;
ignored=ignored(problem~="",:);
if ~isempty(ignored)
    warning('RAVEN:assignMetaNetXIDs:decisions','%d of %d decisions do not apply to the model; see report.ignoredDecisions.',height(ignored),height(decisions))
end
end

function [fixed,rejected]=addDecision(fixed,rejected,decision,entry)
if decision=="accept"
    fixed=entry;
elseif decision=="none"
    fixed=-1;
else
    rejected=[rejected;entry];
end
end

function index=currentEntry(id,known,deprecated)
%Index of an entry, or of its successor if there is one successor only
index=0;
for step=1:10
    [isKnown,position]=ismember(id,known);
    if isKnown
        index=position;
        return
    end
    id=unique(deprecated.to(deprecated.from==id));
    if ~isscalar(id)
        return
    end
end
end

function rxn=applyReactionDecisions(rxn,decision)
%Decisions take precedence over the matches of a reaction
for i=find(decision.fixed~=0 | ~cellfun(@isempty,decision.rejected))'
    if decision.fixed(i)>0
        rxn.match{i}=decision.fixed(i);
        rxn.written(i)=true;
        rxn.isDecided(i)=true;
    elseif decision.fixed(i)<0
        rxn.match{i}=zeros(0,1);
        rxn.written(i)=false;
        rxn.isDecided(i)=true;
    else
        isRejected=ismember(rxn.match{i},decision.rejected{i});
        rxn.written(i)=rxn.written(i) && ~any(isRejected);
        rxn.match{i}=rxn.match{i}(~isRejected);
        if isempty(rxn.match{i}) && ~isnan(rxn.level(i))
            rxn.level(i)=0;
        end
    end
end
end

function ids=newIds(rows,write,update)
ids=rows.current;
if ~write
    return
end
isWritten=ismember(rows.status,["new" "update"]) | ...
    (rows.status=="replace" & (rows.isAccepted | (update & ~rows.isRisky)));
ids(isWritten)=rows.proposed(isWritten);
ids(rows.status=="none")="";
end

function model=writeIds(model,type,name,rows)
isChanged=rows.newId~=rows.current;
isEmpty=rows.newId=="";
if any(isChanged & ~isEmpty)
    model=editMiriam(model,type,find(isChanged & ~isEmpty),name,cellstr(rows.newId(isChanged & ~isEmpty)),'replace');
end
if any(isChanged & isEmpty)
    model=editMiriam(model,type,find(isChanged & isEmpty),name,'','remove');
end
end

function counts=countStatus(type,rows)
[group,status]=findgroups(rows.status);
number=accumarray(group,1);
order=["confirmed" "new" "update" "replace" "keep" "none" "open" "not eligible"];
[~,rank]=ismember(status,order);
[~,rank]=sort(rank);
counts=table(repmat(type,numel(rank),1),status(rank),number(rank),'VariableNames',{'type','status','number'});
end

function printSummary(report,isWritten,mets,rxns)
for type=["metabolites" "reactions"]
    rows=report.summary(report.summary.type==type,:);
    fprintf('MetaNetX ids of %d %s: %s\n',sum(rows.number),type,strjoin(compose("%d %s",rows.number,rows.status),", "));
end
if isWritten
    fprintf('Written: %d ids of metabolites and %d ids of reactions\n',sum(mets.newId~=mets.current),sum(rxns.newId~=rxns.current));
end
if ~isempty(report.modelChanges)
    fprintf('Marked as errors of the model: %d, see report.modelChanges\n',height(report.modelChanges));
end
nCompounds=numel(unique(mets.compound(mets.needsDecision)));
fprintf('For a decision: %d compounds and %d reactions\n',nCompounds,sum(rxns.needsDecision));
end
