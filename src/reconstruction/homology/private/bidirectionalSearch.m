function [blastStructure,dbHashes,txtOutput]=bidirectionalSearch(organismID,...
    fastaFile,modelIDs,refFastaFiles,tool,developMode,hideVerbose)
% bidirectionalSearch  Protein search between an organism and template organisms.
%
% The files, the parsing and the cleanup that getBlast and getDiamond share.
% All temporary files are in one folder, which is deleted when the function
% ends, also after an error.
%
% Parameters
% ----------
% organismID, fastaFile, modelIDs, refFastaFiles : char or cell
%     as in getBlast.
% tool : struct
%     the search program, with the fields:
%
%     - name : char, name used in error messages.
%     - message : char, format of the progress message for a query and a
%       database id.
%     - delimiter : char, column delimiter of the output.
%     - makeDb : function handle, command that builds the database db from
%       a FASTA file, as makeDb(fasta, db).
%     - search : function handle, command that searches a query FASTA file
%       in a database, as search(query, db, out, cores).
%     - hash : function handle, hash of a database, as hash(db, message)
%       with the console output of makeDb.
% developMode : logical
%     true to fill dbHashes and txtOutput.
% hideVerbose : logical
%     true to print no status messages.
%
% Returns
% -------
% blastStructure : struct
%     as from getBlast.
% dbHashes : cell
%     the hash of each database: the organism, then each template.
% txtOutput : cell
%     the unparsed output of each search, in the order of blastStructure.

organismID=char(organismID);
modelIDs=cellstr(modelIDs);
refFastaFiles=cellstr(refFastaFiles);
nRef=numel(refFastaFiles);
if numel(modelIDs)~=nRef
    error('RAVEN:badInput','modelIDs and refFastaFiles must have the same number of elements.');
end

workDir=tempname;
if ispc && contains(workDir,' ')
    warning(['MATLAB assigned ''%s'' as temporary file path, but it '...
             'contains a space character, which is not compatible with '...
             'BLAST. A temporary folder in ''C:\\tempRAVEN\\'' is used '...
             'instead.'],workDir)
    workDir=tempname('C:\tempRAVEN');
end

%A file without a full path is in the current folder
sources=checkFileExistence([cellstr(fastaFile);refFastaFiles(:)],1);
mkdir(workDir);
cleanup=onCleanup(@() rmdir(workDir,'s'));
files=cell(nRef+1,1);
for i=1:nRef+1
    files{i}=fullfile(workDir,sprintf('proteins_%d.fa',i));
    copyfile(sources{i},files{i});
end

%Use all logical cores assigned to MATLAB
cores=evalc('feature(''numcores'')');
cores=regexp(cores,'MATLAB was assigned: (\d+)','tokens','once');
cores=cores{1};

dbHashes={};
txtOutput=cell(1,2*nRef);
hits=cell(1,2*nRef);
ids=[{organismID};modelIDs(:)];
for d=1:nRef+1
    dbDir=fullfile(workDir,sprintf('db_%d',d));
    mkdir(dbDir);
    db=fullfile(dbDir,'proteins');
    message=runCommand(tool.makeDb(files{d},db),[tool.name ' (building the database)']);
    if developMode
        dbHashes{end+1}=tool.hash(db,message); %#ok<AGROW>
    end
    %Every template is searched in the organism, and the organism in every template
    if d==1
        queries=2:nRef+1;
    else
        queries=1;
    end
    for q=queries
        k=q-1;
        if d>1
            k=nRef+d-1;
        end
        if ~hideVerbose
            fprintf(tool.message,ids{q},ids{d});
        end
        out=fullfile(workDir,sprintf('hits_%d.txt',k));
        runCommand(tool.search(files{q},db,out,cores),tool.name);
        [hits{k},txtOutput{k}]=readHits(out,tool.delimiter,developMode);
        hits{k}.fromId=ids{q};
        hits{k}.toId=ids{d};
    end
    rmdir(dbDir,'s');
end

fields={'fromId','toId','fromGenes','toGenes','evalue','identity','aligLen','bitscore','ppos'};
blastStructure=orderfields([hits{:}],fields);
if ~developMode
    txtOutput={};
end
end

function message=runCommand(command,name)
[status,message]=system(command);
if status~=0
    error('%s did not run successfully, error:\n%s',name,strip(message))
end
end

function [hits,txt]=readHits(file,delimiter,keepText)
%A search without hits writes an empty file, which readtable cannot read
info=dir(file);
txt='';
if info.bytes==0
    genes=cell(0,2);
    values=zeros(0,5);
else
    A=readtable(file,'Delimiter',delimiter,'Format','%s%s%f%f%f%f%f','ReadVariableNames',false);
    genes=A{:,1:2};
    values=A{:,3:7};
    if keepText
        txt=importdata(file);
    end
end
hits.fromGenes=genes(:,1);
hits.toGenes=genes(:,2);
hits.evalue=values(:,1);
hits.identity=values(:,2);
hits.aligLen=values(:,3);
hits.bitscore=values(:,4);
hits.ppos=values(:,5);
end
