function mapped=mapIDsViaMNXref(type,ids,source,target,varargin)
% mapIDsViaMNXref  Translate database identifiers with MNXref.
%
% Two identifiers belong together if MNXref links them to the same MetaNetX
% entry.
%
% Parameters
% ----------
% type : char
%     'mets' or 'rxns'.
% ids : char or cell
%     the identifiers, without the name of the database.
% source : char
%     the database of ids: 'metanetx.chemical', 'bigg.metabolite', 'chebi',
%     'hmdb', 'kegg.compound', 'kegg.drug', 'kegg.glycan', 'lipidmaps',
%     'metacyc.compound' or 'seed.compound' for metabolites, and
%     'metanetx.reaction', 'bigg.reaction', 'kegg.reaction',
%     'metacyc.reaction', 'rhea' or 'seed.reaction' for reactions.
% target : char
%     the database to translate to, one of the same names.
%
% Name-Value Arguments
% --------------------
% mnxref : char or struct
%     the MNXref release, or a reference of loadMNXref (default '4.5').
%
% Returns
% -------
% mapped : cell
%     one cell array of identifiers per element of ids, which is empty if there
%     is no translation. It can hold several identifiers, also obsolete ones
%     that the database still redirects.
%
% Notes
% -----
% An identifier translates to all entries that MNXref gives for it. The
% function does not compare names or formulas; assignMetaNetXIDs does so for
% the metabolites of a model. Deprecated MetaNetX ids are followed to their
% successors.
%
% Examples
% --------
%     mapped = mapIDsViaMNXref('mets', {'C00031'}, 'kegg.compound', 'bigg.metabolite');
%     mapped = mapIDsViaMNXref('rxns', 'R00299', 'kegg.reaction', 'metanetx.reaction');
%
% See also
% --------
% assignMetaNetXIDs, loadMNXref, mapKEGGToModel

p=parseRAVENargs(varargin, {'mnxref','4.5'});
ref=p.mnxref;
if ~isstruct(ref)
    ref=loadMNXref('version',ref);
end
ids=string(reshape(convertCharArray(ids),[],1));
source=string(source);
target=string(target);
if strcmp(type,'mets')
    names=["metanetx.chemical" "bigg.metabolite" "chebi" "hmdb" "kegg.compound" "kegg.drug" "kegg.glycan" "lipidmaps" "metacyc.compound" "seed.compound"];
    [known,xref,replaced]=deal(ref.chem.id,ref.chemXref,ref.chemDepr);
elseif strcmp(type,'rxns')
    names=["metanetx.reaction" "bigg.reaction" "kegg.reaction" "metacyc.reaction" "rhea" "seed.reaction"];
    [known,xref,replaced]=deal(ref.rxn.id,ref.rxnXref,ref.rxnDepr);
else
    error('RAVEN:mapIDsViaMNXref:type','type must be ''mets'' or ''rxns''.')
end
if ~all(ismember([source target],names))
    error('RAVEN:mapIDsViaMNXref:database','source and target must be one of: %s',strjoin(names,', '))
end

%Entries of the identifiers, as rows of identifier and entry
n=numel(ids);
nE=numel(known);
if source==names(1)
    [position,~,successors]=resolveMNXids(ids,known,replaced);
    isKnown=position>0;
    successors(isKnown)=num2cell(position(isKnown));
    entries=sparse(repeatRows((1:n)',cellfun(@numel,successors)),vertcat(zeros(0,1),successors{:}),1,n,nE);
else
    keys=regexprep(ids,"^(CHEBI:|META:)","","ignorecase");
    if source=="hmdb"
        keys="HMDB"+pad(regexprep(keys,"^HMDB0*",""),7,'left','0');
    end
    entries=lookupMNXkeys(source+":"+keys,(1:n)',xref,n,nE);
end

%Identifiers of the target database for these entries
if target==names(1)
    links=speye(nE);
    keys=known;
else
    isTarget=find(startsWith(xref.key,target+":"));
    count=xref.first(isTarget+1)-xref.first(isTarget);
    index=repeatRows(xref.first(isTarget),count)+(0:sum(count)-1)'-repeatRows(cumsum([0;count(1:end-1)]),count);
    links=sparse(xref.entry(index),repeatRows((1:numel(isTarget))',count),1,nE,numel(isTarget));
    keys=extractAfter(xref.key(isTarget),target+":");
end
[row,column]=find(entries*links);
[row,order]=sort(row(:));
mapped=mat2cell(cellstr(keys(column(order))),accumarray(row,1,[n 1]),1);
end
