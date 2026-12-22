function [blastStructure,diamondReport]=getDiamond(organismID,fastaFile,...
    modelIDs,refFastaFiles,varargin)
% getDiamond  Bidirectional BLAST with DIAMOND against template organisms.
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
%     true if diamondReport is filled, as used in the unit test for DIAMOND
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
% diamondReport : struct
%     structure containing MD5 hashes for FASTA database files and
%     unparsed DIAMOND output data. The fields are empty if developMode is
%     false.
%
% Notes
% -----
% This function calls DIAMOND to perform a bidirectional homology search
% between the organism of interest and a set of other organisms using the
% "--more-sensitive" setting from DIAMOND, with at most 500 hits per
% protein, as BLAST+. getBlast() gives the most
% sensitive results; getDiamond() is >15x faster. The blastStructure is in
% the same format as that obtained from getBlast().
%
% Examples
% --------
%     [blastStructure,diamondReport] = getDiamond(organismID,fastaFile,...
%        modelIDs,refFastaFiles,developMode,hideVerbose);
%
% See also
% --------
% getModelFromHomology, getBlast, runSuppOrth

p=parseRAVENargs(varargin, {'developMode',false; 'hideVerbose',false});
developMode=p.developMode;
hideVerbose=p.hideVerbose;

%Get the directory for RAVEN Toolbox
ravenPath=findRAVENroot();

%Identify the operating system
if ispc
    binEnd='.exe';
elseif ismac
    binEnd='.mac';
else
    binEnd='';
end

%Fetch the DIAMOND binary on demand if it is not already present
diamond=fullfile(ravenPath,'src','external','diamond',['diamond' binEnd]);
if ~exist(diamond,'file')
    downloadRavenBinaries({'diamond'},'errorOnFailure',true);
end

tool.name='DIAMOND';
tool.message='Running DIAMOND blastp with "%s" against "%s"..\n';
tool.delimiter='\t';
tool.makeDb=@(fasta,db) ['"' diamond '" makedb --in "' fasta '" --db "' db '"'];
%The DIAMOND default of 25 targets per query cuts off large gene families
tool.search=@(query,db,out,cores) ['"' diamond '" blastp --query "' query '" --out "' out ...
    '" --db "' db '" --more-sensitive --max-target-seqs 500 --outfmt 6 qseqid sseqid evalue ' ...
    'pident length bitscore ppos --threads ' cores];
tool.hash=@(db,message) char(regexp(message,'[a-f0-9]{32}','match'));

[blastStructure,diamondReport.dbHashes,diamondReport.diamondTxtOutput]=...
    bidirectionalSearch(organismID,fastaFile,modelIDs,refFastaFiles,tool,developMode,hideVerbose);
end
