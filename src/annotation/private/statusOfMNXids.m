function [mets,rxns]=statusOfMNXids(model,compounds,rxnInput,result,ref)
% statusOfMNXids  Compare the MetaNetX ids of a model with the chosen entries.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% compounds, rxnInput : struct
%     the output of collectMNXinput.
% result : struct
%     the output of decideMNXids.
% ref : struct
%     the reference of loadMNXref.
%
% Returns
% -------
% mets, rxns : table
%     one row per metabolite and reaction, see assignMetaNetXIDs. The column
%     isRisky marks replacements that need a decision.

nM=numel(model.mets);
c=compounds.ofMet;
compIds=string(model.comps(:));
entryId=@(index) textAt(ref.chem.id,index);
entryName=@(index) textAt(ref.chem.name,index);
[rxnMets,rxnColumns]=find(model.S);
used=unique([reshape(c(rxnMets),[],1) rxnColumns(:)],'rows');
nInReactions=accumarray(used(:,1),1,[numel(compounds.name) 1]);

%Metabolites
current=currentIds(model,'metMiriams','metanetx.chemical',nM);
status=strings(nM,1);
detail=strings(nM,1);
state=strings(nM,1);
currentName=strings(nM,1);
isRisky=false(nM,1);
proposed=zeros(nM,1);
proposed(result.written(c))=result.entry(c(result.written(c)));
allIds=unique(vertcat(strings(0,1),current{:}));
[position,isDeprecated,successorsOf]=resolveMNXids(allIds,ref.chem.id,ref.chemDepr);
known=position>0;
isAccepted=result.reason(c)=="decision";
number=str2double(extractAfter(pad(allIds,4),4));
isOther=~known & ~isDeprecated & ismember(number,double(ref.chem.otherIds));
for i=1:nM
    p=proposed(i);
    ids=current{i};
    successors=[];
    index=0;
    if isempty(ids)
        state(i)="none";
    else
        j=find(allIds==ids(1));
        if known(j)
            index=position(j);
            currentName(i)=ref.chem.name(index);
            state(i)="valid";
            if ~ref.chem.inRxn(index)
                state(i)="in no reaction";
            end
        elseif isDeprecated(j)
            state(i)="deprecated";
            successors=successorsOf{j};
        elseif isOther(j)
            state(i)="in no reaction";
        else
            state(i)="not in MNXref";
        end
    end
    if isscalar(successors)
        currentName(i)=ref.chem.name(successors);
    end
    related=[index(index>0);successors];
    isSame=p>0 && any(isSameSkeleton(ref,related,p));
    if p>0
        if isempty(ids)
            status(i)="new";
        elseif isscalar(ids) && ids==ref.chem.id(p)
            status(i)="confirmed";
        elseif any(ids==ref.chem.id(p))
            status(i)="replace"; detail(i)="several ids, one is confirmed";
        elseif any(successors==p) && allHaveSuccessor(ids,p,allIds,successorsOf)
            status(i)="update"; detail(i)="successor of a deprecated id";
        elseif any(successors==p)
            status(i)="replace"; detail(i)="several ids, the first has this successor";
        elseif ~isAccepted(i) && state(i)=="valid" && isSame && hasStereo(ref,index) && ~hasStereo(ref,p)
            status(i)="keep"; detail(i)="the present id is more specific";
        elseif isSame && state(i)=="in no reaction"
            status(i)="replace"; detail(i)="entry for the same compound that is in no reaction";
        elseif isSame
            status(i)="replace"; detail(i)="other form of the same compound";
        elseif state(i)=="not in MNXref"
            status(i)="replace"; detail(i)="id is not in MNXref";
        else
            status(i)="replace"; detail(i)="another compound"; isRisky(i)=true;
        end
    elseif result.reason(c(i))=="decision"
        status(i)="none"; detail(i)="decision: no entry fits";
    else
        status(i)="open"; detail(i)=result.reason(c(i));
        if state(i)=="deprecated" && isscalar(successors)
            detail(i)=detail(i)+"; the present id has the successor "+ref.chem.id(successors);
        end
    end
end
names=repmat("",nM,1);
if isfield(model,'metNames')
    names=string(model.metNames(:));
end
formula=repmat("",nM,1);
if isfield(model,'metFormulas')
    formula=string(model.metFormulas(:));
end
candidates=joinIds(cellfun(@(x) ref.chem.id(x(1:min(end,5))),result.candidates,'UniformOutput',false));
mets=table(string(model.mets(:)),names,compIds(model.metComps(:)),formula,joinIds(current),currentName,state, ...
    status,detail,entryId(proposed),entryName(proposed),result.reason(c),candidates(c),nInReactions(c),c,isRisky&~isAccepted,isAccepted, ...
    'VariableNames',{'id','name','compartment','formula','current','currentName','currentState','status','detail', ...
    'proposed','proposedName','evidence','candidates','nReactions','compound','isRisky','isAccepted'});

%Reactions
nR=numel(model.rxns);
current=currentIds(model,'rxnMiriams','metanetx.reaction',nR);
status=strings(nR,1);
detail=strings(nR,1);
state=strings(nR,1);
isRisky=false(nR,1);
proposed=zeros(nR,1);
matching=result.rxn.match;
level=result.rxn.level;
isWritten=result.rxn.written;
proposed(isWritten)=vertcat(matching{isWritten});
allIds=unique(vertcat(strings(0,1),current{:}));
[position,isDeprecated,successorsOf]=resolveMNXids(allIds,ref.rxn.id,ref.rxnDepr);
isAccepted=result.rxn.isDecided;
levelText=["one exact match" "one match, H+ differs" "one match, water differs"];
for i=1:nR
    p=proposed(i);
    ids=current{i};
    related=[];
    successors=[];
    if isempty(ids)
        state(i)="none";
    else
        j=find(allIds==ids(1));
        if position(j)>0
            state(i)="valid"; related=position(j);
        elseif isDeprecated(j)
            state(i)="deprecated";
            successors=successorsOf{j};
            related=successors;
        else
            state(i)="not in MNXref";
        end
    end
    if ~result.rxn.isCompared(i) && p==0
        status(i)="not eligible"; detail(i)=rxnInput.skipped(i);
        if detail(i)==""
            detail(i)="more than 25 participants";
        end
        continue
    end
    relation="different";
    order=["same" "transport" "forms" "different" "unknown"];
    related=related(1:min(end,5));
    found=strings(numel(related),1);
    for j=1:numel(related)
        found(j)=relationOf(i,related(j),result,ref);
    end
    if ~isempty(found)
        [~,rank]=ismember(found,order);
        relation=order(min(rank));
    end
    if p>0
        if isempty(ids)
            status(i)="new";
        elseif isscalar(ids) && ids==ref.rxn.id(p)
            status(i)="confirmed";
        elseif any(ids==ref.rxn.id(p))
            status(i)="replace"; detail(i)="several ids, one is confirmed";
        elseif any(successors==p) && allHaveSuccessor(ids,p,allIds,successorsOf)
            status(i)="update"; detail(i)="successor of a deprecated id";
        elseif any(successors==p)
            status(i)="replace"; detail(i)="several ids, the first has this successor";
        elseif state(i)=="not in MNXref"
            status(i)="replace"; detail(i)="id is not in MNXref";
        elseif state(i)=="deprecated" && relation~="different"
            status(i)="replace"; detail(i)="deprecated id of the same reaction";
        elseif isAccepted(i)
            status(i)="replace"; detail(i)="another reaction";
        elseif relation=="same"
            status(i)="keep"; detail(i)="same reaction, H+ differs";
        elseif relation=="forms" && level(i)==2
            status(i)="keep"; detail(i)="same reaction with other forms of the compounds";
        elseif relation=="forms"
            status(i)="replace"; detail(i)="other forms of the same compounds";
        elseif relation=="transport"
            status(i)="replace"; detail(i)="the present id moves H+ or its charge differently"; isRisky(i)=true;
        else
            status(i)="replace"; detail(i)="another reaction"; isRisky(i)=true;
        end
    elseif isAccepted(i)
        status(i)="none"; detail(i)="decision: no entry fits";
    else
        status(i)="open";
        if isnan(level(i))
            detail(i)="a metabolite has no candidate";
        elseif level(i)==0
            detail(i)="no MNXref reaction with this equation";
        elseif numel(matching{i})>1
            detail(i)=sprintf('%d MNXref reactions match',numel(matching{i}));
        elseif level(i)==1 || (level(i)==2 && ~result.rxn.isTransport(i))
            detail(i)="waits for a metabolite";
        else
            detail(i)=levelText(level(i));
        end
        if ~isempty(ids) && (any(ismember(related,matching{i})) || relation=="same")
            detail(i)=detail(i)+"; the present id fits the equation";
        elseif ~isempty(ids) && relation=="different" && ~isempty(related)
            detail(i)=detail(i)+"; the present id has another equation";
        end
    end
end
names=repmat("",nR,1);
if isfield(model,'rxnNames')
    names=string(model.rxnNames(:));
end
evidence=strings(nR,1);
isMatched=level>0;
evidence(isMatched)=levelText(level(isMatched));
several=cellfun(@numel,matching)>1;
evidence(several)=replace(evidence(several),"one","several");
evidence(isAccepted)="decision";
candidates=joinIds(cellfun(@(x) ref.rxn.id(x(1:min(end,5))),matching,'UniformOutput',false));
rxns=table(string(model.rxns(:)),names,joinIds(current),state,status,detail,textAt(ref.rxn.id,proposed), ...
    evidence,candidates,isRisky,isAccepted,'VariableNames',{'id','name','current','currentState','status','detail', ...
    'proposed','evidence','candidates','isRisky','isAccepted'});
end

function relation=relationOf(i,r,result,ref)
%Whether MNXref reaction r is the reaction i of the model: "same" (H+ may
%differ), "transport" (the same, but H+ differs per compartment), "forms" (other
%stereochemistry or charge), "different" or "unknown" (a compound has no entry)
used=unique(result.net.core(result.net.first(i):result.net.first(i+1)-1,1));
if isempty(used) || any(result.entry(used)==0)
    relation="unknown";
    return
end
relation="different";
present=unique(ref.rxn.met(ref.rxn.first(r):ref.rxn.first(r+1)-1));
candidates=cell(numel(result.entry),1);
for j=used'
    e=result.entry(j);
    isForm=present~=e & (isSameSkeleton(ref,present,e) | (strcmpi(ref.chem.name(present),ref.chem.name(e)) & ref.chem.name(e)~=""));
    candidates{j}=[present(present==e);present(isForm)];
end
[level,assigned]=compareMNXreaction(i,r,result.net,candidates,ref);
if level==0 || level==3
    return
elseif any(result.entry(assigned(:,1))~=assigned(:,2))
    relation="forms";
elseif level==2 && result.rxn.isTransport(i)
    relation="transport";
else
    relation="same";
end
end

function isTrue=allHaveSuccessor(ids,entry,allIds,successorsOf)
%Whether entry is a successor of each of the ids of one annotation
[~,position]=ismember(ids,allIds);
isTrue=all(cellfun(@(x) any(x==entry),successorsOf(position)));
end

function isSame=isSameSkeleton(ref,index,other)
%Whether entries have the same first block of the InChIKey, that is the same
%atoms and bonds
key=ref.chem.inchikey(other);
isSame=false(numel(index),1);
if key~=""
    isSame=startsWith(ref.chem.inchikey(index),extractBefore(key,15));
end
isSame=isSame(:);
end

function has=hasStereo(ref,index)
key=ref.chem.inchikey(index);
has=key~="" & ~contains(key,"-UHFFFAOYSA");
end

function values=currentIds(model,field,name,n)
%The MetaNetX ids of each object, as string arrays
values=repmat({strings(0,1)},n,1);
if ~isfield(model,field)
    return
end
for i=find(~cellfun(@isempty,model.(field)(:)))'
    miriam=model.(field){i};
    text=string(miriam.value(strcmp(miriam.name,name)));
    text=strip(split(strjoin([text(:);""],";"),";"));
    values{i}=unique(text(text~=""),'stable');
end
end

function text=textAt(values,index)
text=strings(numel(index),1);
text(index>0)=values(index(index>0));
end

function text=joinIds(values)
text=cellfun(@(x) strjoin(reshape(x,1,[]),";"),values,'UniformOutput',false);
text(cellfun(@isempty,values))={""};
text=vertcat(strings(0,1),text{:});
end
