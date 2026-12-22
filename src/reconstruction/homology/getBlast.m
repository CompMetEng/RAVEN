function [blastStructure,blastReport]=getBlast(organismID,fastaFile,...
    modelIDs,refFastaFiles,varargin)
% getBlast  Bidirectional BLAST between an organism and template organisms.
%
% Parameters
% ----------
% organismID : char
%     the id of the organism of interest. This should also match with the
%     id supplied to getModelFromHomology.
% fastaFile : char
%     a FASTA file with the protein sequences for the organism of interest.
% modelIDs : cell
%     a cell array of model ids. These must match the "model.id" fields in
%     the "models" structure if the output is to be used with
%     getModelFromHomology.
% refFastaFiles : cell
%     a cell array with the paths to the corresponding FASTA files.
%
% Name-Value Arguments
% --------------------
% developMode : logical
%     true if blastReport is filled, as used in the unit test for BLAST+
%     (default false).
% hideVerbose : logical
%     true if no status messages should be printed (default false).
%
% Returns
% -------
% blastStructure : struct
%     structure array with one element per search direction and template
%     organism (2 times the number of modelIDs), containing the bidirectional
%     homology measurements (fromId, toId, fromGenes, toGenes, evalue,
%     identity, aligLen, bitscore and ppos) for use by getModelFromHomology.
% blastReport : struct
%     structure containing MD5 hashes for FASTA database files and
%     unparsed BLAST output data. The fields are empty if developMode is
%     false.
%
% Notes
% -----
% This function calls BLAST+ to perform a bidirectional homology test
% between the organism of interest and a set of other organisms using
% standard settings. The only filtering this function applies is the removal
% of hits with an E-value higher than 10e-5.
%
% Examples
% --------
%     [blastStructure,blastReport] = getBlast(organismID,fastaFile,...
%        modelIDs,refFastaFiles,developMode,hideVerbose);
%
% See also
% --------
% getModelFromHomology, getDiamond, runSuppOrth

p=parseRAVENargs(varargin, {'developMode',false; 'hideVerbose',false});
developMode=p.developMode;
hideVerbose=p.hideVerbose;

%Get the directory for RAVEN Toolbox
ravenPath=findRAVENroot();

%Identify the operating system
if ispc
    binEnd='.exe';
    setenv('BLASTDB_LMDB_MAP_SIZE','1000000');
elseif ismac
    binEnd='.mac';
else
    binEnd='';
end

%Fetch the BLAST+ binaries on demand if they are not already present
binDir=fullfile(ravenPath,'src','external','blast+');
if ~exist(fullfile(binDir,['blastp' binEnd]),'file')
    downloadRavenBinaries({'blast+'},'errorOnFailure',true);
end

tool.name='BLAST+';
tool.message='BLASTing "%s" against "%s"..\n';
tool.delimiter=',';
tool.makeDb=@(fasta,db) ['"' fullfile(binDir,['makeblastdb' binEnd]) '" -in "' fasta ...
    '" -out "' db '" -dbtype prot'];
tool.search=@(query,db,out,cores) ['"' fullfile(binDir,['blastp' binEnd]) '" -query "' query ...
    '" -out "' out '" -db "' db '" -evalue 10e-5 -outfmt ' ...
    '"10 qseqid sseqid evalue pident length bitscore ppos" -num_threads "' cores '"'];
dbFiles={'phr','pot','psq','pto'};
tool.hash=@(db,message) cellfun(@(x) filemd5([db '.' x]),dbFiles,'UniformOutput',false);

[blastStructure,dbHashes,blastTxtOutput]=bidirectionalSearch(organismID,fastaFile,...
    modelIDs,refFastaFiles,tool,developMode,hideVerbose);
for i=1:numel(dbFiles)
    blastReport.dbHashes.(dbFiles{i})=cellfun(@(x) x{i},dbHashes,'UniformOutput',false);
end
blastReport.blastTxtOutput=blastTxtOutput;
end

function hash = filemd5(path)
%Compute MD5 of a file via the Java MessageDigest API (no toolbox required).
md  = java.security.MessageDigest.getInstance('MD5');
fis = java.io.FileInputStream(java.io.File(path));
buf = javaArray('byte', 65536);
while true
    n = fis.read(buf);
    if n < 0; break; end
    md.update(buf, 0, n);
end
fis.close();
bytes = typecast(md.digest(), 'uint8');
hash  = lower(sprintf('%02x', bytes));
end
