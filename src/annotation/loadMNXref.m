function ref=loadMNXref(varargin)
% loadMNXref  Load the MNXref tables of MetaNetX, downloading them if needed.
%
% MNXref links the metabolites and reactions of many databases to MetaNetX
% entries. On first use the function downloads the tables of one release from
% https://www.metanetx.org (about 200 MB), builds the reference structure from
% them and stores it as a .mat file. Later calls read that file, and calls
% within one MATLAB session return the structure from memory.
%
% The reference holds every metabolite entry that occurs in a MetaNetX
% reaction or that is linked to BiGG, ChEBI, HMDB, KEGG, LIPID MAPS, MetaCyc
% or SEED. Entries known only to other sources are listed by number in
% chem.otherIds.
%
% Name-Value Arguments
% --------------------
% version : char
%     the MNXref release (default '4.5').
% dataDir : char
%     folder for the .mat file (default src/annotation/mnxref in the RAVEN
%     folder, or a folder of the MATLAB preferences if that is not writable).
% sourceDir : char
%     folder with the .tsv files of the release, from which the .mat file is
%     then built instead of downloading them (default ''). The links between KEGG reactions and pathways
%     are read from kegg_reaction_pathway.tsv in this folder if it exists.
% rebuild : logical
%     build the .mat file again although it exists (default false).
%
% Returns
% -------
% ref : struct
%     the reference, with the fields:
%
%     - version : the MNXref release.
%     - chem : metabolite entries, with id, name, formula, charge, inchikey,
%       heavy (index of the formula without hydrogen, 0 if it has no fixed
%       composition), hMinusCharge, inRxn (occurs in a reaction) and
%       otherIds.
%     - names, looseNames, chemXref, skeletons : lookup tables to metabolite
%       entries from lower-case names, names with letters and digits only,
%       database identifiers and the first block of InChIKeys. They have the
%       fields key, first and entry; the entries of key(i) are
%       entry(first(i):first(i+1)-1).
%     - heavyKeys : the formulas that chem.heavy refers to.
%     - chemDepr, rxnDepr : deprecated ids (from) and their successors (to).
%     - rxn : reactions, with id, equation, the stoichiometry without H+ and
%       water (first, met, comp, coef), nProton and nWater per compartment,
%       nMet, and the sparse matrices ec and pathway.
%     - ecNumbers, pathways : the columns of rxn.ec and rxn.pathway.
%     - rxnXref : lookup table from database identifiers to reactions.
%
% Notes
% -----
% MNXref is distributed under CC BY 4.0, except where its sources have other
% terms; the header of the .tsv files lists them. The links between KEGG
% reactions and pathways are read from https://rest.kegg.jp, which is open to
% academic users. Without them rxn.pathway is empty.
%
% Examples
% --------
%     ref = loadMNXref();
%     ref = loadMNXref('sourceDir', 'downloads/mnxref');
%
% See also
% --------
% assignMetaNetXIDs, mapIDsViaMNXref

p=parseRAVENargs(varargin, {'version','4.5'; 'dataDir',''; 'sourceDir',''; 'rebuild',false});
version=char(p.version);
persistent loaded loadedFile
folder=char(p.dataDir);
if isempty(folder)
    folder=defaultFolder(version);
end
matFile=fullfile(folder,['mnxref_' version '.mat']);
if ~p.rebuild && isfile(matFile)
    if isempty(loaded) || ~strcmp(loadedFile,matFile)
        loaded=load(matFile);
        loadedFile=matFile;
    end
    ref=loaded;
    return
end
if ~isfolder(folder)
    mkdir(folder);
end
%The file gets its name when it is complete, for processes that run in parallel
partFile=[tempname(folder) '.mat'];
fid=fopen(partFile,'w');
if fid<0
    error('RAVEN:loadMNXref:folder','Cannot write to %s. Give another folder with ''dataDir''.',folder)
end
fclose(fid);
cleanupPart=onCleanup(@() deleteIfFile(partFile));
sourceDir=char(p.sourceDir);
if isempty(sourceDir)
    sourceDir=tempname;
    mkdir(sourceDir);
    cleanup=onCleanup(@() rmdir(sourceDir,'s'));
    downloadTables(sourceDir,version);
end
fprintf('Building the MNXref %s reference... ',version);
ref=buildReference(sourceDir,version);
save(partFile,'-struct','ref','-v7');
movefile(partFile,matFile);
fprintf('COMPLETE\n');
loaded=ref;
loadedFile=matFile;
end

function folder=defaultFolder(version)
% The RAVEN folder, or the MATLAB preferences if RAVEN is not writable and
% does not have this version
folder=fullfile(findRAVENroot(),'src','annotation','mnxref');
existing=folder;
if ~isfolder(folder)
    existing=fileparts(folder);
end
[~,attributes]=fileattrib(existing);
if ~attributes.UserWrite && ~isfile(fullfile(folder,['mnxref_' version '.mat']))
    folder=fullfile(prefdir,'RAVEN','mnxref');
end
end

function deleteIfFile(file)
if isfile(file)
    delete(file);
end
end

function downloadTables(folder,version)
url=['https://www.metanetx.org/ftp/' version '/mnxref_tsv.tar.gz'];
file=fullfile(folder,'mnxref_tsv.tar.gz');
fprintf('Downloading MNXref %s from metanetx.org (about 200 MB)... ',version);
options=weboptions('Timeout',120);
websave(file,url,options);
expected=regexp(char(webread([url '.md5'],weboptions('Timeout',60,'ContentType','text'))),'[0-9a-f]{32}','match','once');
if ~strcmp(expected,md5File(file))
    error('RAVEN:loadMNXref:checksum','The download of MNXref %s is incomplete or damaged. Try again.',version)
end
untar(file,folder);
delete(file);
fprintf('COMPLETE\n');
end

function sum=md5File(file)
md=java.security.MessageDigest.getInstance('MD5');
fid=fopen(file,'r');
cleanup=onCleanup(@() fclose(fid));
while true
    chunk=fread(fid,2^24,'*uint8');
    if isempty(chunk)
        break
    end
    md.update(typecast(chunk,'int8'));
end
sum=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

function ref=buildReference(folder,version)
file=@(name) fullfile(folder,[name '.tsv']);
ref.version=version;

%Reactions
r=readColumns(file('reac_prop'),'%s%s%*s%s%*[^\n]');
rxnId=r{1};
equation=r{2};
classes=r{3};
[reaction,side,coef,met,comp]=parseEquations(equation);
inReaction=unique(met);

%Metabolite entries to keep: in a reaction, or linked to a supported database
databases={'bigg.metabolite','kegg.compound','kegg.drug','kegg.glycan','chebi','hmdb','lipidmaps','metacyc.compound','seed.compound'};
x=readColumns(file('chem_xref'),'%s%s%*[^\n]',@(c) startsWith(c{1},strcat(databases,':')));
kept=unique([inReaction;x{2}]);

%Properties of the entries
other=cell(0,1);
c=readColumns(file('chem_prop'),'%s%s%*s%s%s%*s%*s%s%*[^\n]',@keepEntry);
    function keep=keepEntry(columns)
        keep=ismember(columns{1},kept);
        other{end+1,1}=str2double(extractAfter(string(columns{1}(~keep)),'MNXM'));
    end
[c{1},order]=sort(c{1});
c(2:5)=cellfun(@(v) v(order),c(2:5),'UniformOutput',false);
ref.chem.id=string(c{1});
if ~all(ismember(["MNXM1" "WATER"],ref.chem.id))
    error('RAVEN:loadMNXref:release','MNXref %s has no entries MNXM1 and WATER for H+ and water. Use release 4.0 or later.',version)
end
ref.chem.name=string(c{2});
ref.chem.formula=string(c{3});
ref.chem.charge=str2double(c{4});
ref.chem.inchikey=string(c{5});
other=vertcat(other{:});
ref.chem.otherIds=uint32(sort(other(~isnan(other))));
[formulas,~,position]=unique(ref.chem.formula);
[heavy,hydrogen]=formulaKey(formulas);
[ref.heavyKeys,~,heavyIndex]=unique(heavy);
ref.chem.heavy=heavyIndex(position);
ref.chem.heavy(ref.heavyKeys(ref.chem.heavy)=="")=0;
ref.chem.hMinusCharge=hydrogen(position)-ref.chem.charge;
ref.chem.inRxn=ismember(ref.chem.id,inReaction);

%Identifiers of other databases
[~,entry]=ismember(x{2},c{1});
source=string(regexprep(x{1}(entry>0),'^chebi:CHEBI:','chebi:'));
entry=entry(entry>0);
number=regexp(cellstr(source),'^hmdb:HMDB0*(\d+)$','tokens','once');
isHMDB=~cellfun(@isempty,number);
source(isHMDB)="hmdb:HMDB"+pad(string([number{isHMDB}]'),7,'left','0');
ref.chemXref=lookupTable(source,entry);
hasKey=find(ref.chem.inchikey~="");
ref.skeletons=lookupTable(extractBefore(ref.chem.inchikey(hasKey),15),hasKey);

%Names and synonyms
isSynonym=@(v) ismember(v{2},c{1}) & ~startsWith(v{3},'secondary/obsolete') & ~strcmp(v{3},'');
n=readColumns(file('chem_xref'),'%s%s%s%*[^\n]',isSynonym);
[~,entry]=ismember(n{2},c{1});
[pairs,first]=unique(strcat(string(entry),char(9),string(n{3}))); %#ok<ASGLU>
entry=entry(first);
synonyms=cellfun(@(s) strsplit(s,'||'),n{3}(first),'UniformOutput',false);
entry=repeatRows(entry,cellfun(@numel,synonyms));
synonyms=lower(string([synonyms{:}]'));
ref.names=lookupTable(synonyms,entry);
loose=regexprep(synonyms,'[^a-z0-9]','');
ref.looseNames=lookupTable(loose(loose~=""),entry(loose~=""));

%Deprecated entries
ref.chemDepr=deprecated(file('chem_depr'));
ref.rxnDepr=deprecated(file('reac_depr'));

%Stoichiometry, with H+ and water set apart
[~,met]=ismember(met,c{1});
isProton=ismember(met,find(ismember(ref.chem.id,["MNXM1";"MNXM01"])));
isWater=ismember(met,find(ref.chem.id=="WATER" | (ref.chem.formula=="H2O" & ismember(lower(ref.chem.name),["h2o";"water"]))));
[comps,~,comp]=unique(comp); %MNXD1 is the first compartment, MNXD2 the second
nRxns=numel(rxnId);
valid=true(nRxns,1);
valid(reaction(isnan(coef)))=false;
coef=coef.*side;
if numel(comps)>2
    error('RAVEN:loadMNXref:compartments','MNXref %s uses more than two compartments in a reaction, which is not supported.',version)
end
ref.rxn.id=string(rxnId);
ref.rxn.equation=string(equation);
ref.rxn.nProton=full(sparse(reaction(isProton),comp(isProton),coef(isProton),nRxns,2));
ref.rxn.nWater=full(sparse(reaction(isWater),comp(isWater),coef(isWater),nRxns,2));
core=~isProton & ~isWater;
[key,~,position]=unique([reaction(core) comp(core) met(core)],'rows');
total=accumarray(position,coef(core));
isUsed=total~=0 & valid(key(:,1));
key=key(isUsed,:);
nMet=accumarray(key(:,1),1,[nRxns 1]);
ref.rxn.nMet=nMet;
ref.rxn.first=cumsum([1;nMet]);
ref.rxn.met=key(:,3);
ref.rxn.comp=key(:,2);
ref.rxn.coef=total(isUsed);

%EC numbers and database identifiers of the reactions
numbers=regexp(classes,'[^;,|]+','match');
row=repeatRows((1:nRxns)',cellfun(@numel,numbers));
numbers=string([numbers{:}]');
isEC=~cellfun(@isempty,regexp(numbers,'^\d+\.\d+','once'));
[ref.ecNumbers,~,column]=unique(numbers(isEC));
ref.rxn.ec=sparse(row(isEC),column,true,nRxns,numel(ref.ecNumbers));
x=readColumns(file('reac_xref'),'%s%s%*[^\n]',@(c) startsWith(c{1},{'bigg.reaction:','kegg.reaction:','metacyc.reaction:','rhea:','seed.reaction:'}));
[~,entry]=ismember(x{2},rxnId);
ref.rxnXref=lookupTable(string(x{1}(entry>0)),entry(entry>0));

%KEGG pathways of the reactions, without the overview maps
pairs=keggPathways(fullfile(folder,'kegg_reaction_pathway.tsv'));
[ref.pathways,~,column]=unique(pairs(:,2));
[isKnown,position]=ismember("kegg.reaction:"+pairs(:,1),ref.rxnXref.key);
[position,column]=deal(position(isKnown),column(isKnown));
count=ref.rxnXref.first(position+1)-ref.rxnXref.first(position);
row=ref.rxnXref.entry(repeatRows(ref.rxnXref.first(position),count)+withinGroup(count));
ref.rxn.pathway=sparse(row,repeatRows(column,count),1,nRxns,numel(ref.pathways))>0;
end

function [reaction,side,coef,met,comp]=parseEquations(equation)
%One element per participant; side is -1 for the left and 1 for the right
sides=split(string(equation),' = ');
[reaction,side,participants]=deal(cell(2,1));
for i=1:2
    tokens=regexp(cellstr(sides(:,i)),'(\S+) (\S+?)@(\S+)','tokens');
    reaction{i}=repeatRows((1:numel(tokens))',cellfun(@numel,tokens));
    side{i}=repmat(2*i-3,numel(reaction{i}),1);
    tokens=[tokens{:}];
    participants{i}=vertcat(tokens{:});
end
reaction=vertcat(reaction{:});
side=vertcat(side{:});
participants=vertcat(participants{:});
coef=str2double(participants(:,1));
met=participants(:,2);
comp=participants(:,3);
end

function table=lookupTable(key,entry)
%Entries per key, both sorted
[table.key,~,group]=unique(key);
pairs=unique([group(:) entry(:)],'rows');
table.first=cumsum([1;accumarray(pairs(:,1),1,[numel(table.key) 1])]);
table.entry=pairs(:,2);
end

function pairs=deprecated(file)
c=readColumns(file,'%s%s%*[^\n]');
pairs.from=string(c{1});
pairs.to=string(c{2});
end

function index=withinGroup(count)
%0,1,..,n-1 for each group of n
index=(0:sum(count)-1)'-repeatRows(cumsum([0;count(1:end-1)]),count);
end

function pairs=keggPathways(file)
pairs=strings(0,2);
try
    if isfile(file)
        text=fileread(file);
    else
        text=webread('https://rest.kegg.jp/link/pathway/reaction',weboptions('Timeout',60,'ContentType','text'));
    end
catch ME
    warning('RAVEN:loadMNXref:pathways',['Cannot read the pathways of the KEGG reactions (%s). ' ...
        'The reference is built without them; use ''rebuild'' to try again.'],ME.message)
    return
end
tokens=regexp(text,'rn:(R\d+)\s+path:(?:map|rn)(\d+)','tokens');
tokens=vertcat(tokens{:});
pairs=unique(string(tokens),'rows');
pairs=pairs(~startsWith(pairs(:,2),["010","011","012"]),:);
end

function columns=readColumns(file,format,filter)
%Read selected columns of a MNXref table in blocks, keeping the rows that
%pass the filter
fid=fopen(file,'r','n','UTF-8');
if fid<0
    error('RAVEN:loadMNXref:missingFile','Cannot read %s.',file)
end
cleanup=onCleanup(@() fclose(fid));
position=ftell(fid);
line=fgetl(fid);
while ischar(line) && startsWith(line,'#')
    position=ftell(fid);
    line=fgetl(fid);
end
if ~ischar(line)
    error('RAVEN:loadMNXref:emptyFile','%s has no rows.',file)
end
fseek(fid,position,'bof');
blocks=cell(0,1);
while ~feof(fid)
    block=textscan(fid,format,2e5,'Delimiter','\t','Whitespace','','EndOfLine','\n');
    if nargin>2
        keep=filter(block);
        block=cellfun(@(c) c(keep),block,'UniformOutput',false);
    end
    blocks{end+1,1}=block; %#ok<AGROW>
end
blocks=vertcat(blocks{:});
columns=cell(1,size(blocks,2));
for i=1:numel(columns)
    columns{i}=vertcat(blocks{:,i});
end
end
