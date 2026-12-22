function newModel=addMets(model,metsToAdd,varargin)
% addMets  Add metabolites to a model.
%
% The function checks neither MIRIAM formats nor forbidden characters in metabolite ids.
%
% Parameters
% ----------
% model : struct
%     a model structure.
% metsToAdd : struct
%     the metabolite structure, which can have the following fields:
%
%     - mets : cell array with unique strings that identify each
%       metabolite (optional, default: ids numbered with the prefix defined
%       below)
%     - metNames : cell array with the names of each metabolite (optional if
%       mets is given, default: the ids)
%     - compartments : cell array with the compartment of each metabolite.
%       Each entry must match model.comps. A single string, or a cell array
%       with one entry, assigns all metabolites to that compartment
%     - b : Nx1 or Nx2 matrix with equality constraints for each
%       metabolite (optional, default 0)
%     - unconstrained : vector describing if each metabolite is an exchange
%       metabolite (1) or not (0) (optional, default 0)
%     - inchis : cell array with InChI strings (optional, default "")
%     - metSmiles : cell array with SMILES strings (optional, default "")
%     - metFormulas : cell array with the formulas (optional, default "")
%     - metMiriams : cell array with MIRIAM structures, or one structure for
%       all metabolites (optional, default [])
%     - metCharges : metabolite charge (optional, default NaN)
%     - metDeltaG : Gibbs free energy of formation at biochemical standard
%       condition in kJ/mol (optional, default NaN)
%     - metNotes : cell array with metabolite notes as strings, or one note
%       for all metabolites (optional, default "")
%
% Name-Value Arguments
% --------------------
% copyInfo : logical
%     true to copy annotation that is not given in metsToAdd from the metabolite with
%     the same name in another compartment of the model (default true).
% prefix : char
%     prefix of the generated metabolite ids when metsToAdd.mets is not specified. If ids
%     with the prefix exist in the model, the numbering starts at the highest
%     existing number plus 1 (default "m_").
%
% Returns
% -------
% newModel : struct
%     an updated model structure.
%
% Examples
% --------
%     newModel = addMets(model, metsToAdd, copyInfo, prefix);
%
% Notes
% -----
% When multiple metabolites are added at once, metMiriams is a cell array with one MIRIAM
% structure per metabolite (example with ChEBI and KEGG):
%
%     metsToAdd.metMiriams{1} = struct("name",{{"chebi";"kegg.compound"}},...
%         "value",{{"CHEBI:18072";"C11821"}});
%     metsToAdd.metMiriams{2} = struct("name",{{"chebi";"kegg.compound"}},...
%         "value",{{"CHEBI:31132";"C12248"}});

p=parseRAVENargs(varargin, {'copyInfo',true; 'prefix','m_'});
copyInfo=p.copyInfo;
prefix=char(p.prefix);

newModel=model;

if isempty(metsToAdd)
    return;
end

%Check some stuff regarding the required fields
if ~isfield(metsToAdd,'mets')
    metsToAdd.metNames=convertCharArray(metsToAdd.metNames);
    metsToAdd.mets=generateNewIds(newModel,'mets',prefix,numel(metsToAdd.metNames));
else
    metsToAdd.mets=convertCharArray(metsToAdd.mets);
end
if ~isfield(metsToAdd,'metNames')
    metsToAdd.metNames=metsToAdd.mets;
else
    metsToAdd.metNames=convertCharArray(metsToAdd.metNames);
end
nMets=numel(metsToAdd.mets);
nOldMets=numel(model.mets);
if numel(metsToAdd.metNames)~=nMets
    error('RAVEN:badInput','metsToAdd.metNames must have the same number of elements as metsToAdd.mets');
end
if ~isfield(metsToAdd,'compartments')
    error('RAVEN:badInput','compartments is a required field in metsToAdd');
end
metsToAdd.compartments=convertCharArray(metsToAdd.compartments);
%If only one compartment is given, assume it is for all metabolites
if isscalar(metsToAdd.compartments)
    metsToAdd.compartments=repmat(metsToAdd.compartments,nMets,1);
elseif numel(metsToAdd.compartments)~=nMets
    error('RAVEN:badInput','metsToAdd.compartments must have the same number of elements as metsToAdd.mets');
end

%Check that no metabolite ids are already present in the model
I=ismember(metsToAdd.mets,model.mets);
if any(I)
    error('RAVEN:badInput','One or more elements in metsToAdd.mets are already present in model.mets: %s',...
        strjoin(metsToAdd.mets(I),', '));
end

%Check that all the compartments could be found
[I, metsToAdd.metComps]=ismember(metsToAdd.compartments,model.comps);
if ~all(I)
    error('RAVEN:badInput','metsToAdd.compartments must match model.comps');
end

%Check that the metabolite names are not present in the same compartment
t1=strcat(metsToAdd.metNames(:),'***',metsToAdd.compartments(:));
t2=strcat(model.metNames,'***',model.comps(model.metComps));
if any(ismember(t1,t2))
    EM='One or more elements in metsToAdd.metNames already exist in the same compartments as the one it is being added to';
    error('RAVEN:badInput', '%s', EM);
end

for f={'metCharges','metDeltaG'}
    if isfield(metsToAdd,f{1}) && ~isnumeric(metsToAdd.(f{1}))
        error('RAVEN:badInput','metsToAdd.%s must be of type "double"',f{1});
    end
end
%One note or MIRIAM structure applies to all metabolites
for f={'metNotes','metMiriams'}
    if isfield(metsToAdd,f{1})
        if ischar(metsToAdd.(f{1})) || (~iscell(metsToAdd.(f{1})) && isscalar(metsToAdd.(f{1})))
            metsToAdd.(f{1})={metsToAdd.(f{1})};
        end
        if isscalar(metsToAdd.(f{1}))
            metsToAdd.(f{1})=repmat(metsToAdd.(f{1}),nMets,1);
        end
    end
end

if isfield(metsToAdd,'b') && ~isfield(newModel,'b')
    newModel.b=zeros(nOldMets,1);
end
newModel=appendEntries(newModel,'met',metsToAdd);

if isfield(metsToAdd,'b')
    if size(metsToAdd.b,1)~=nMets
        error('RAVEN:badInput','metsToAdd.b must have the same number of elements as metsToAdd.mets');
    end
    %A single column is both the lower and the upper bound
    nColumns=max(size(newModel.b,2),size(metsToAdd.b,2));
    if size(newModel.b,2)<nColumns
        newModel.b=repmat(newModel.b,1,nColumns);
    end
    if size(metsToAdd.b,2)<nColumns
        metsToAdd.b=repmat(metsToAdd.b,1,nColumns);
    end
    newModel.b(nOldMets+1:end,:)=metsToAdd.b;
end

if copyInfo==true
    %Fill what is missing for the new metabolites from an existing one with
    %the same name
    [hasTwin, twin]=ismember(metsToAdd.metNames(:),model.metNames);
    new=nOldMets+find(hasTwin);
    twin=twin(hasTwin);
    for f={'inchis','metSmiles','metFormulas','metMiriams'}
        if isfield(newModel,f{1})
            isMissing=cellfun(@isempty,newModel.(f{1})(new));
            newModel.(f{1})(new(isMissing))=newModel.(f{1})(twin(isMissing));
        end
    end
    for f={'metCharges','metDeltaG'}
        if isfield(newModel,f{1})
            isMissing=isnan(newModel.(f{1})(new));
            newModel.(f{1})(new(isMissing))=newModel.(f{1})(twin(isMissing));
        end
    end
end
end
