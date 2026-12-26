function result=decideMNXids(compounds,rxns,ref,useDirections)
% decideMNXids  Choose the MNXref entries of compounds and reactions.
%
% Names, database identifiers and structures propose entries for each
% compound. The reactions are then compared with those of MNXref over all
% proposed entries, and the matches count as evidence for the compounds.
%
% Parameters
% ----------
% compounds : struct
%     one element per field and compound: name (string), formula and charge
%     (cell arrays with all values of the compound), xref (cell array of
%     string arrays such as "chebi:15377"), inchikey (cell array of string
%     arrays), fixed (index of the entry that a decision assigns, -1 for no
%     entry and 0 without a decision) and rejected (cell array with the
%     indexes of rejected entries).
% rxns : struct
%     the reactions, with ec and subSystems (cell arrays of string arrays),
%     and compared (logical, false for reactions that are left out), and the
%     participants as one list: rxn, compound, comp and coef.
% ref : struct
%     the reference of loadMNXref.
% useDirections : logical
%     write compounds on which three directions of evidence agree. If false,
%     they are proposed only.
%
% Returns
% -------
% result : struct
%     with the fields:
%
%     - entry : index of the best entry per compound, 0 if there is none.
%     - written : true if the evidence is sufficient to write it.
%     - byDirections : true if entry rests on three directions of evidence.
%     - reason : the evidence, or why the compound needs a decision.
%     - candidates : cell array with the entries in order of their score.
%     - rxn : the reactions, with match (cell array of matching reactions),
%       level (0 none, 1 exact, 2 H+ differs, 3 H+ and water differ, NaN if a
%       metabolite has no entry), isCompared, isTransport and written.
%     - net : the participants per reaction, as used for matching.
%     - channel, votes : matrices of compounds x entries with the entries that
%       each database, structure and name propose, and the number of matched
%       reactions that use them.

nC=numel(compounds.name);
nE=numel(ref.chem.id);
[isProton,isWater]=specialCompounds(compounds);
[heavy,hMinusCharge]=compoundFormulas(compounds,ref);

%Entries proposed by each kind of evidence
[channel,weight]=proposeEntries(compounds,ref);
score=sparse(nC,nE);
identifiers=sparse(nC,nE);
support=sparse(nC,nE);
for i=1:numel(channel)
    n=sum(channel{i},2);
    score=score+spdiags(weight(i)./max(full(n),1),0,nC,nC)*channel{i};
    if i<=7
        identifiers=identifiers+channel{i};
    else
        support=support+channel{i};
    end
end
%The databases copy ids from each other, so they are one kind of evidence
support=support+spones(identifiers);
[c,e,s]=find(score);
agrees=formulaCheck(c,e,heavy,ref);
s=s+(agrees>0)-3*(agrees<0);
keep=s>0;
[c,e,s,agrees]=deal(c(keep),e(keep),s(keep)+0.75*ref.chem.inRxn(e(keep)),agrees(keep));
[~,order]=sortrows([c -s e]);
[c,e,s,agrees]=deal(c(order),e(order),s(order),agrees(order));
first=cumsum([1;accumarray(c,1,[nC 1])]);
rejected=cellfun(@(x) x(:),compounds.rejected,'UniformOutput',false);

%Entries that take part in the matching of reactions
candidates=cell(nC,1);
candidateScore=cell(nC,1);
for i=1:nC
    if compounds.fixed(i)>0
        candidates{i}=compounds.fixed(i);
        candidateScore{i}=0;
        continue
    elseif compounds.fixed(i)<0
        continue
    end
    rows=first(i):first(i+1)-1;
    rows=rows(agrees(rows)>=0 & ~ismember(e(rows),rejected{i}));
    rows=rows(1:min(end,40));
    if ~isempty(rows)
        rows=rows(s(rows)>=s(rows(1))-3);
        rows=rows(1:min(end,8));
    end
    candidates{i}=e(rows);
    candidateScore{i}=s(rows);
end
isSpecial=isProton|isWater;

%Compare the reactions twice; the first round orders the candidates
E=sparse(rxnOfParticipant(ref),ref.rxn.met,1,numel(ref.rxn.id),nE); %reactions x entries
nets=reactionNets(rxns,isProton,isWater);
pairs=candidatePairs(nets,candidates,E,ref);
matches=matchAll(nets,pairs,candidates,ref);
bonus=reactionEvidence(matches,nC,nE);
ordered=candidates;
for i=find(any(bonus,2))'
    value=candidateScore{i}+min(full(bonus(i,candidates{i}))',4);
    [~,order]=sort(-value);
    ordered{i}=candidates{i}(order);
end
matches=matchAll(nets,pairs,ordered,ref);
bonus=reactionEvidence(matches,nC,nE);

%Decide per compound
entry=zeros(nC,1);
written=false(nC,1);
reason=repmat("no candidate",nC,1);
isTie=false(nC,1);
named=channel{9};
for i=1:nC
    if isProton(i)
        entry(i)=find(ref.chem.id=="MNXM1"); written(i)=true; reason(i)="H+";
        continue
    elseif isWater(i)
        entry(i)=find(ref.chem.id=="WATER"); written(i)=true; reason(i)="water";
        continue
    elseif compounds.fixed(i)>0
        entry(i)=compounds.fixed(i); written(i)=true; reason(i)="decision";
        continue
    elseif compounds.fixed(i)<0
        reason(i)="decision";
        continue
    end
    rows=(first(i):first(i+1)-1)';
    rows=rows(~ismember(e(rows),rejected{i}));
    if isempty(rows)
        continue
    end
    best=e(rows(1));
    isUnique=isscalar(rows) || s(rows(1))-s(rows(2))>=0.5;
    lead=leadingEntry(bonus(i,:));
    entry(i)=best;
    if isUnique && agrees(rows(1))>0
        nKinds=full(support(i,best));
        if lead~=0 && lead~=best
            reason(i)="reactions point to another entry";
        elseif nKinds>=2
            written(i)=true; reason(i)="several kinds of evidence";
        elseif lead==best
            written(i)=true; reason(i)="one kind of evidence and a reaction";
        else
            reason(i)="one kind of evidence only";
        end
    elseif isUnique && agrees(rows(1))<0
        reason(i)="formula differs";
    elseif isUnique
        reason(i)="formula cannot be compared";
        if lead==best
            reason(i)="formula cannot be compared, a reaction agrees";
        end
    else
        reason(i)="several entries fit";
        if lead~=0 && formulaCheck(i,lead,heavy,ref)>0
            %Used as context for the other compounds, but not written
            entry(i)=lead; written(i)=true; isTie(i)=true;
        end
    end
end

%Guards
isChecked=written & ~isSpecial & compounds.fixed==0;
keggOf=keggIdsOfEntries(ref);
for i=find(isChecked)'
    if hydrogenCheck(i,entry(i),hMinusCharge,ref)<0
        reason(i)="hydrogen and charge differ";
    elseif any(named(i,:)) && ~named(i,entry(i))
        reason(i)="name belongs to another entry";
    elseif isMainNameOfOther(compounds.name(i),entry(i),setdiff(find(named(i,:)),rejected{i}),keggOf,ref)
        reason(i)="name belongs to another entry";
    elseif ~ref.chem.inRxn(entry(i))
        reason(i)="entry is in no reaction";
    else
        continue
    end
    written(i)=false;
end
shared=written & ~isSpecial;
count=accumarray(entry(shared),1,[nE 1]);
isShared=shared;
isShared(shared)=count(entry(shared))>1;
written(isShared & compounds.fixed==0)=false;
reason(isShared & compounds.fixed==0)="two compounds have this entry";

%Use all directions of evidence for the compounds that are left. Names and
%formulas that contradict the entry, and ties, still need a decision
isTie=isTie & written;
context=struct('entry',entry,'written',written,'isSpecial',isSpecial);
byDirections=false(nC,1);
open=find(~written & entry>0);
[proposed,evidence]=weighDirections(open,context,channel,compounds,rxns,nets,matches,heavy,hMinusCharge,rejected,E,ref);
isNew=proposed>0 & ~ismember(reason(open),["several entries fit" "name belongs to another entry" "hydrogen and charge differ"]);
entry(open(isNew))=proposed(isNew);
byDirections(open(isNew))=true;
reason(open(isNew))="three directions: "+evidence(isNew);
written(open(isNew))=useDirections;
written(isTie)=false;
reason(isTie)="several entries fit";

%Stereo labels in the names
for i=find(written & ~isSpecial & compounds.fixed==0)'
    if labelsClash(compounds.name(i),ref.chem.name(entry(i)))
        written(i)=false; byDirections(i)=false; reason(i)="stereo labels differ";
    end
end

result.entry=entry;
result.written=written;
result.byDirections=byDirections;
result.reason=reason;
result.candidates=ordered;
result.rxn=writtenReactions(matches,nets,entry,written,ref);
result.net=nets;
result.channel=channel;
result.votes=bonus;
end

function isTrue=isMainNameOfOther(name,entry,others,keggOf,ref)
%Whether the name is the main name of one of the others with another structure,
%as synonyms and identifiers can be given to the wrong one of two compounds.
%Only entries with KEGG ids of their own count, as MNXref also has several
%entries for one compound, for example its ring and its open form
name=lower(name);
isTrue=false;
if lower(ref.chem.name(entry))==name
    return
end
others=reshape(others,[],1);
others=others(lower(ref.chem.name(others))==name & ref.chem.inRxn(others));
keys=ref.chem.inchikey([entry;others]);
if isempty(others) || any(keys=="")
    return
end
skeletons=extractBefore(keys,15);
if any(skeletons(2:end)==skeletons(1)) || ~any(keggOf(:,entry))
    return
end
isTrue=any(any(keggOf(:,others),1) & ~any(keggOf(:,others) & keggOf(:,entry),1));
end

function keggOf=keggIdsOfEntries(ref)
%Sparse logical matrix of KEGG compound ids x entries
rows=find(startsWith(ref.chemXref.key,"kegg.compound:"));
n=ref.chemXref.first(rows+1)-ref.chemXref.first(rows);
index=repeatRows(ref.chemXref.first(rows),n)+(0:sum(n)-1)'-repeatRows(cumsum([0;n(1:end-1)]),n);
keggOf=sparse(repeatRows((1:numel(rows))',n),ref.chemXref.entry(index),true,numel(rows),numel(ref.chem.id));
end

function matches=writtenReactions(matches,nets,entry,written,ref)
%A reaction is written if one MNXref reaction matches it, H+ differs at most
%in a conversion, and all its compounds are written with the matched entries
matches.written=cellfun(@numel,matches.match)==1 & (matches.level==1 | (matches.level==2 & ~nets.isTransport));
for i=find(matches.written)'
    used=nets.core(nets.first(i):nets.first(i+1)-1,1);
    r=matches.match{i};
    matches.written(i)=all(written(used)) && ...
        all(ismember(entry(used),ref.rxn.met(ref.rxn.first(r):ref.rxn.first(r+1)-1)));
end
matches.isCompared=nets.compared;
matches.isDecided=false(numel(nets.compared),1);
end

function [heavy,hMinusCharge]=compoundFormulas(compounds,ref)
%Per compound the comparable formulas, as index in ref.heavyKeys (-1 if the
%reference has no such formula), and hydrogen minus charge
nC=numel(compounds.name);
heavy=cell(nC,1);
hMinusCharge=cell(nC,1);
row=repeatRows((1:nC)',cellfun(@numel,compounds.formula));
[key,hydrogen]=formulaKey(vertcat(strings(0,1),compounds.formula{:}));
[~,index]=ismember(key,ref.heavyKeys);
index(index==0)=-1;
for i=1:nC
    rows=row==i;
    rows(rows)=key(rows)~="";
    heavy{i}=index(rows);
    difference=hydrogen(rows)-reshape(compounds.charge{i},1,[]);
    hMinusCharge{i}=round(difference(:));
end
end

function agrees=formulaCheck(c,e,heavy,ref)
%1 if the formulas agree without hydrogen, -1 if they differ, 0 if one of
%them is missing or not comparable. c is a list, or one compound for all e
key=ref.chem.heavy(e);
agrees=zeros(numel(e),1);
if isscalar(c)
    c=repmat(c,numel(e),1);
end
for i=1:numel(e)
    if key(i)>0 && ~isempty(heavy{c(i)})
        agrees(i)=2*any(heavy{c(i)}==key(i))-1;
    end
end
end

function agrees=hydrogenCheck(c,e,hMinusCharge,ref)
%Protonation keeps hydrogen minus charge; reduction changes it
agrees=zeros(numel(e),1);
value=ref.chem.hMinusCharge(e);
known=hMinusCharge{c};
known=known(~isnan(known));
if ~isempty(known)
    isKnown=~isnan(value);
    agrees(isKnown)=2*ismember(round(value(isKnown)),known)-1;
end
end

function [channel,weight]=proposeEntries(compounds,ref)
%One matrix of compounds x entries per kind of evidence: seven databases, the
%structure, the exact name and a name that differs in signs only
nC=numel(compounds.name);
nE=numel(ref.chem.id);
databases=["chebi" "kegg" "bigg" "hmdb" "lipidmaps" "metacyc" "seed"];
weight=[2 2 2 1.5 2 2 1.5 3 2 1];
channel=cell(1,10);
row=repeatRows((1:nC)',cellfun(@numel,compounds.xref));
xref=vertcat(strings(0,1),compounds.xref{:});
for i=1:7
    isUsed=startsWith(xref,databases(i));
    channel{i}=lookupMNXkeys(xref(isUsed),row(isUsed),ref.chemXref,nC,nE);
end
%Structures: the same stereochemistry if possible, otherwise the same skeleton.
%A structure without stereochemistry supports every form
row=repeatRows((1:nC)',cellfun(@numel,compounds.inchikey));
keys=vertcat(strings(0,1),compounds.inchikey{:});
skeleton=lookupMNXkeys(extractBefore(keys,15),row,ref.skeletons,nC,nE);
hasStereo=~contains(keys,"-UHFFFAOYSA");
[c,e]=find(skeleton);
isFull=false(numel(c),1);
for i=1:numel(c)
    isFull(i)=any(extractBefore(keys(row==c(i) & hasStereo),26)==extractBefore(ref.chem.inchikey(e(i)),26));
end
hasFull=accumarray(c,isFull,[nC 1])>0;
keep=isFull | ~hasFull(c);
channel{8}=sparse(c(keep),e(keep),1,nC,nE);
%Names: exact without regard to case, otherwise letters and digits only
channel{9}=lookupMNXkeys(lower(compounds.name),(1:nC)',ref.names,nC,nE);
loose=regexprep(lower(compounds.name),'[^a-z0-9]','');
isMissing=find(~any(channel{9},2) & loose~="");
channel{10}=lookupMNXkeys(loose(isMissing),isMissing,ref.looseNames,nC,nE);
end

function nets=reactionNets(rxns,isProton,isWater)
%Net participants per reaction: core(first(i):first(i+1)-1,:) has the
%columns compound, compartment and coefficient; H+ and water are in proton
%and water, one cell per reaction with the columns compartment and coefficient
nR=numel(rxns.compared);
kind=zeros(numel(rxns.compound),1); %0 core, -1 proton, -2 water
kind(isProton(rxns.compound))=-1;
kind(isWater(rxns.compound))=-2;
compound=rxns.compound;
compound(kind<0)=kind(kind<0);
[key,~,group]=unique([rxns.rxn compound rxns.comp],'rows');
coef=accumarray(group,rxns.coef,[size(key,1) 1]);
keep=abs(coef)>1e-9;
key=[key(keep,:) coef(keep)];
nParticipants=accumarray(key(:,1),1,[nR 1]);
nets.ids=rxns.id;
nets.compared=rxns.compared & nParticipants<=25;
isCore=key(:,2)>0;
nets.nCore=accumarray(key(isCore,1),1,[nR 1]);
nets.first=cumsum([1;nets.nCore]);
nets.core=key(isCore,2:4);
nets.rxn=key(isCore,1);
nets.nComps=accumarray(key(:,1),key(:,3),[nR 1],@(x) numel(unique(x)));
nets.isTransport=nets.nComps>1;
nets.proton=perReaction(key(key(:,2)==-1,[1 3 4]),nR);
nets.water=perReaction(key(key(:,2)==-2,[1 3 4]),nR);
end

function rows=perReaction(table,nR)
rows=mat2cell(table(:,2:3),accumarray(table(:,1),1,[nR 1]),2);
end

function rxn=rxnOfParticipant(ref)
rxn=repeatRows((1:numel(ref.rxn.id))',ref.rxn.nMet);
end

function pairs=candidatePairs(nets,candidates,E,ref)
%Reactions of the model and of MNXref with as many participants, in which
%every compound of the one has a candidate entry in the other
nC=numel(candidates);
nR=numel(nets.compared);
n=cellfun(@numel,candidates);
C=sparse(vertcat(candidates{:}),repeatRows((1:nC)',n),1,size(E,2),nC);
isUsed=nets.compared(nets.rxn);
A=spones(sparse(nets.core(isUsed,1),nets.rxn(isUsed),1,nC,nR));
pairs.noCandidate=full(any(A(n==0,:),1))';
A(:,pairs.noCandidate)=0;
[r,i,found]=find(spones(E*C)*A);
nCompounds=full(sum(A,1))';
keep=found==nCompounds(i) & ref.rxn.nMet(r)==nets.nCore(i);
pairs.rxn=i(keep);
pairs.mnx=r(keep);
end

function matches=matchAll(nets,pairs,candidates,ref)
%Compare all pairs and keep the best ones per reaction
nR=numel(nets.compared);
nP=numel(pairs.rxn);
level=zeros(nP,1);
assigned=cell(nP,1);
for i=1:nP
    [level(i),assigned{i}]=compareMNXreaction(pairs.rxn(i),pairs.mnx(i),nets,candidates,ref);
end
isMatch=find(level>0);
best=accumarray(pairs.rxn(isMatch),level(isMatch),[nR 1],@min,0);
matches.level=best;
matches.level(pairs.noCandidate)=NaN;
isBest=isMatch(level(isMatch)==best(pairs.rxn(isMatch)));
n=accumarray(pairs.rxn(isBest),1,[nR 1]);
[~,order]=sortrows([pairs.rxn(isBest) pairs.mnx(isBest)]);
isBest=isBest(order);
matches.match=mat2cell(pairs.mnx(isBest),n,1);
matches.isTransport=nets.isTransport;
%Entries that the matches assign, each reaction with a total weight of 1
rows=vertcat(zeros(0,2),assigned{isBest});
share=repeatRows(1./n(pairs.rxn(isBest)),cellfun(@(x) size(x,1),assigned(isBest)));
matches.assigned=[rows share(:)];
end

function bonus=reactionEvidence(matches,nC,nE)
%Rounded, so that ties do not depend on the order of the sum
bonus=round(sparse(matches.assigned(:,1),matches.assigned(:,2),matches.assigned(:,3),nC,nE),9);
end

function lead=leadingEntry(votes)
%The entry with at least twice the votes of any other, or 0
[~,entry,value]=find(votes);
[value,order]=sort(value,'descend');
lead=0;
if isscalar(value) || (numel(value)>1 && value(1)>=2*value(2))
    lead=entry(order(1));
end
end

function [proposed,evidence]=weighDirections(open,context,channel,compounds,rxns,nets,matches,heavy,hMinusCharge,rejected,E,ref)
%Entries for the open compounds on which three directions of evidence agree,
%one of them the name, while none points to another entry
nR=numel(nets.compared);
proposed=zeros(numel(open),1);
evidence=strings(numel(open),1);
isKnown=context.written & ~context.isSpecial;
isTaken=false(size(E,2),1);
isTaken(context.entry(isKnown))=true;

%Kinds of evidence from the compound itself
kinds={spones(channel{9}+channel{10}), channel{8}, sparse(0)};
kinds{3}=channel{1};
for i=2:7
    kinds{3}=kinds{3}+channel{i};
end
kinds{3}=spones(kinds{3});

%The most common entries, which say little as reaction partners
degree=full(sum(E,1))';
[~,order]=sort(degree,'descend');
isCommon=false(size(E,2),1);
isCommon(order(1:min(40,end)))=true;
partners=E*spdiags(double(~isCommon),0,size(E,2),size(E,2));

%Enzymes and pathways of the reactions of the model
row=repeatRows((1:nR)',cellfun(@numel,rxns.ec));
[isEC,column]=ismember(vertcat(strings(0,1),rxns.ec{:}),ref.ecNumbers);
ec=sparse(row(isEC),column(isEC),1,nR,numel(ref.ecNumbers));
row=repeatRows((1:nR)',cellfun(@numel,rxns.subSystems));
[~,~,column]=unique(vertcat(strings(0,1),rxns.subSystems{:}));
inSubsystem=spones(sparse(row,column,1,nR,max([column;1])));
hasOne=cellfun(@numel,matches.match)==1 & matches.level>0;
pathway=sparse(nR,numel(ref.pathways));
pathway(hasOne,:)=ref.rxn.pathway(vertcat(matches.match{hasOne}),:);
hasPathway=any(pathway,2);

isUsed=nets.compared(nets.rxn);
rxnsOf=spones(sparse(nets.rxn(isUsed),nets.core(isUsed,1),1,nR,numel(compounds.name)));
for i=1:numel(open)
    b=open(i);
    options=find(any([kinds{1}(b,:);kinds{2}(b,:);kinds{3}(b,:)],1))';
    options=options(formulaCheck(b,options,heavy,ref)>=0 & hydrogenCheck(b,options,hMinusCharge,ref)>=0);
    if any(channel{9}(b,:))
        options=options(full(channel{9}(b,options))'>0);
    end
    options=options(~ismember(options,rejected{b}));
    own=full([kinds{1}(b,options)' kinds{2}(b,options)' kinds{3}(b,options)'])>0;
    isFree=~isTaken(options);
    options=options(isFree);
    own=own(isFree,:);
    in=find(rxnsOf(:,b));
    in=in(1:min(60,end));
    if isempty(options) || isempty(in)
        continue
    end
    votes=zeros(numel(options),4); %equation, partners, enzyme, pathway
    mnxRxns=E(:,options);
    near=partners'*mnxRxns>0; %entries that occur with each option
    enzymes=ref.rxn.ec'*mnxRxns>0;
    pathways=ref.rxn.pathway'*mnxRxns>0;
    isIn=false(nR,1);
    isIn(in)=true;
    list=context.entry;
    withOptions=find(any(mnxRxns,2));
    for r=in'
        others=setdiff(nets.core(nets.first(r):nets.first(r+1)-1,1),b);
        known=list(others(isKnown(others)));
        if numel(known)==numel(others)
            found=false(numel(options),1);
            hits=withOptions(ref.rxn.nMet(withOptions)==nets.nCore(r));
            if ~isempty(known)
                hits=hits(sum(E(hits,known)>0,2)==numel(known));
            end
            candidates=num2cell(list);
            candidates{b}=options;
            for h=hits(:)'
                [level,assigned]=compareMNXreaction(r,h,nets,candidates,ref);
                if level>0
                    found(options==assigned(assigned(:,1)==b,2))=true;
                end
            end
            votes(found,1)=votes(found,1)+1/max(sum(found),1);
        end
        known=known(~isCommon(known));
        if ~isempty(known)
            votes(:,2)=votes(:,2)+full(sum(near(known,:),1))'/numel(known);
        end
        votes(:,3)=votes(:,3)+full(any(enzymes(ec(r,:)>0,:),1))';
        for sub=find(inSubsystem(r,:))
            members=inSubsystem(:,sub)>0 & hasPathway & ~isIn;
            if nnz(members)>=3
                share=full(sum(pathway(members,:),1))'/nnz(members);
                value=full(max(pathways.*share,[],1))';
                votes(:,4)=votes(:,4)+value.*(value>=0.2);
            end
        end
    end
    %One vote for reactions (equation and partners), enzyme and pathway
    choice=[mergeChoices(pick(votes(:,1)),pick(votes(:,2))) pick(votes(:,3)) pick(votes(:,4))];
    decided=unique(choice(choice>0));
    if any(choice==-2) || numel(decided)~=1
        continue
    end
    directions=["name" "structure" "database ids" "reactions" "enzyme" "pathway"];
    agree=[own(decided,:) choice==decided];
    nOwn=sum(own,2);
    if agree(1) && sum(agree)>=3 && ref.chem.inRxn(options(decided)) && all(nOwn<=nOwn(decided))
        proposed(i)=options(decided);
        evidence(i)=join(directions(agree),", ");
    end
end
%Two compounds cannot claim one entry
isNew=find(proposed>0);
count=accumarray(proposed(isNew),1,[size(E,2) 1]);
proposed(isNew(count(proposed(isNew))>1))=0;
end

function choice=pick(votes)
%Index of the option that leads by a quarter, 0 without votes, -1 for a tie
[value,order]=sort(votes,'descend');
choice=0;
if value(1)>0
    choice=order(1);
    if numel(value)>1 && value(2)>0 && value(1)<1.25*value(2)
        choice=-1;
    end
end
end

function choice=mergeChoices(a,b)
%The choice of two related votes; -2 if they point to different options
decided=unique([a(a>0) b(b>0)]);
if numel(decided)>1
    choice=-2;
elseif isscalar(decided)
    choice=decided;
else
    choice=min(a,b);
end
end

function clash=labelsClash(name,other)
%Whether two names have as many R/S or D/L labels, but not the same ones
clash=false;
for pattern=["(?<![A-Za-z])\d*['a-z]?([RS])(?=[,)\]])" "(?<![A-Za-z])([DL])-"]
    labels=cell(1,2);
    names=[name other];
    for i=1:2
        tokens=regexp(char(names(i)),char(pattern),'tokens');
        labels{i}=sort([tokens{:} {}]);
    end
    if ~isempty(labels{1}) && numel(labels{1})==numel(labels{2}) && ~isequal(labels{:})
        clash=true;
    end
end
end
