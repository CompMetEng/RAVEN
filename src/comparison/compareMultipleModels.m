function compStruct = compareMultipleModels(models,varargin)
% compareMultipleModels  Compare two or more condition-specific models.
%
% Compares two or more models on overlap of reactions, metabolites, genes,
% EC-codes, metabolite names and reaction equations (with and without
% compartmentalisation), and on high-dimensional comparisons of the
% reaction content: subsystem coverage, structural similarity, a
% low-dimensional structural projection (skipped when neither tsne nor
% mdscale is available), and an optional functional (task-based) comparison.
%
% Parameters
% ----------
% models : cell
%     cell array of two or more models.
%
% Name-Value Arguments
% --------------------
% printResults : logical
%     true to print the results to the command window (default false).
% plotResults : logical
%     true to plot the results (default false).
% groupVector : double or cell
%     numeric vector or cell array that assigns each model to a group, for
%     example by tissue. The groups colour the points of the structural
%     projection plot (default [], no grouping).
% funcCompare : logical
%     true to run the functional comparison, which requires taskFile
%     (default false).
% taskFile : char
%     name of the task file for the functional comparison, in a format that
%     parseTaskList reads. Required when funcCompare is true.
%
% Returns
% -------
% compStruct : struct
%     structure that contains the comparison results, with fields:
%
%     - modelIDs : cell array of model ids
%     - rxns, mets, genes, eccodes, metNames, equ, uEqu : the overlap for
%       each field, each with sub-fields comparison (binary matrix where each
%       row indicates which models are included in the comparison) and
%       nElements (vector with the number of elements that occur in exactly
%       these models). If at most 10 models have the field, comparison lists
%       all combinations of these models; if more models have it, only the
%       combinations that at least one element has. Empty entries are not
%       counted, and an eccodes entry with several EC numbers separated by
%       semicolons counts as several elements.
%       "equ" are the reaction equations after sorting and "uEqu" are the
%       equations without compartments. The fields rxns, mets and genes
%       compare identifiers; eccodes, metNames, equ and uEqu compare EC
%       codes, metabolite names and reaction equations, which allows
%       overlap between models that use different identifiers.
%     - subsystems : substructure containing subsystem information, with
%       fields matrix (number of reactions per subsystem, subsystems in rows
%       and models in columns) and ID (cell array with the names of all
%       subsystems). Only the first subsystem of each reaction is counted.
%       The field is absent when a model lacks the subSystems field.
%     - reactions : substructure containing reaction information, with
%       fields matrix (binary matrix with reactions in rows and models in
%       columns, used as the input for the model comparisons) and IDs
%       (list of the reactions contained in the reaction matrix)
%     - structComp : matrix with pairwise comparisons of model structure
%       based on (1 - Hamming distance) between models
%     - structCompMap : matrix with the 3D tSNE (or MDS) mapping of model
%       structures based on Hamming distances. It is empty when neither
%       tsne nor mdscale is available.
%     - funcComp : substructure containing function comparison results, with
%       fields matrix (1 for a passed task and 0 for a failed task, tasks in
%       rows and models in columns) and tasks (the descriptions of all
%       tasks). It is present only when funcCompare is true.
%
% Examples
% --------
%     compStruct = compareMultipleModels(models, printResults, ...
%         plotResults, groupVector, funcCompare, taskFile);

% The core comparison (structComp) runs in base MATLAB. The low-dimensional
% projection (structCompMap) and the heatmap clustering additionally use the
% Statistics and Machine Learning Toolbox (tsne/mdscale, linkage); these
% degrade gracefully and are skipped when the toolbox is not available.
%
% See also
% --------
% diffModels : reports the differing values (stoichiometry, bounds, grRules)
%     between two models.

%% Set up input defaults
p=parseRAVENargs(varargin, {'printResults',false; 'plotResults',false; 'groupVector',[]; 'funcCompare',false; 'taskFile',[]});
printResults=p.printResults;
plotResults=p.plotResults;
groupVector=p.groupVector;
if isempty(groupVector)
    groupVector = [];
elseif ~isnumeric(groupVector)
    % convert strings to numeric groups
    [groupNames,~,groupVector] = unique(groupVector);
else
    % generate group names for vector of numbers
    groupNames = arrayfun(@num2str,unique(groupVector),'UniformOutput',false);
end
funcCompare=p.funcCompare;
taskFile=p.taskFile;
if ~isempty(taskFile)
    taskFile=char(taskFile);
end
if numel(models) <= 1
    EM = 'Cannot compare only one model. Use printModelStats if you want a summary of a model';
    error('RAVEN:badInput', '%s', EM);
end
if isempty(taskFile) && funcCompare
    EM = 'Cannot perform the functional comparison without a task file. Specify taskFile or set funcCompare to FALSE.';
    error('RAVEN:badInput', '%s', EM);
end

%% Set up model ID structure
compStruct.modelIDs = {};
fprintf('\n Getting model IDs \n')
for i = 1:numel(models)
    if ~ischar(models{i}.id)  % to deal with non-character IDs (cells, strings, etc)
        compStruct.modelIDs{i,1} = models{i}.id{1};
    else
        compStruct.modelIDs{i,1} = models{i}.id;
    end
    % Equations are computed once here (with and without compartmentalization)
    % so the overlap comparison below can treat them like any other field.
    models{i}.equ=constructEquations(models{i},models{i}.rxns,true,true,true);
    models{i}.uEqu=constructEquations(models{i},models{i}.rxns,false,true,true);
end
fprintf('*** Done \n\n')

%% Compare overlap of reactions, metabolites, genes, EC-codes, metabolite
% names and equations (with and without compartmentalization)
fprintf('\n Comparing overlap of reactions, genes, metabolites and compartments \n')
overlapFields={'rxns','mets','genes','eccodes','metNames','equ','uEqu'};
overlapLabels={'reaction IDs','metabolite IDs','gene IDs','ec-numbers', ...
    'metabolite names','equations with compartment','equations without compartment'};
for i=1:numel(overlapFields)
    field=overlapFields{i};
    [compStruct.(field).comparison,compStruct.(field).nElements]=compareOverlap(models,field);
    if printResults==true
        fprintf(['*** Comparison of ' overlapLabels{i} ':\n']);
        printList(models,compStruct.(field).comparison,compStruct.(field).nElements);
        fprintf('\n\n');
    end
end
fprintf('*** Done \n\n')

%% Compare models structure & function based on high-dimensional methods
% Compare number of reactions in each subsystem in each model using a heatmap
field = 'subSystems';
fprintf('\n Comparing subsystem utilization \n')
if any(~cellfun(@(m) isfield(m,field),models))
    fprintf('\nWARNING: At least one model does not contain the field "subSystems". \n')
    fprintf('         Skipping subsystem comparison. \n\n')
else
    %% Flatten model subSystems field
    % Convert from cell array of cells to cell array of strings
    % NOTE: this function currently only recognizes one subSystem per reaction;
    %       additional subSystems will be ignored!
    for i = 1:numel(models)
        if any(cellfun(@(x) iscell(x), models{i}.subSystems));
            cells = cellfun(@iscell,models{i}.subSystems);
            models{i}.subSystems(cells) = cellfun(@(s) s{1}, models{i}.subSystems(cells), 'UniformOutput', false);
        end
    end
    [id,compMat] = compareModelField(models,field);
    compStruct.subsystems.ID = id;
    compStruct.subsystems.matrix = compMat;
    fprintf('*** Done \n\n')

    if printResults
        % This could use some cleaning up
        fprintf('*** Comparison of reaction subsystem populations:\n\n');

        nrow = min([15,numel(compStruct.subsystems.ID)]);
        ncol = min([10,numel(compStruct.modelIDs)]);
        summaryArray = [{field}, compStruct.modelIDs(1:ncol)'];
        summaryArray = [summaryArray; [compStruct.subsystems.ID(1:nrow), ...
            arrayfun(@num2str,compStruct.subsystems.matrix(1:nrow,1:ncol),'UniformOutput',false)]];

        charArray = [];
        for i = 1:size(summaryArray,2)
            charArray = [charArray, char(strcat(summaryArray(:,i),{'   '}))];
        end
        disp(charArray);
        if numel(compStruct.subsystems.ID) > 15
            fprintf('...\n');
        end
        fprintf('\n\n');
    end

    if plotResults==true
        % Plot all subsystems
        figure;
        plottingData = (compStruct.subsystems.matrix - mean(compStruct.subsystems.matrix,2))./mean(compStruct.subsystems.matrix,2);
        color_map = redblue(length(0:.01:2));
        h = genHeatMap(plottingData',compStruct.subsystems.ID,compStruct.modelIDs,'both','euclidean',color_map,[-1,1]);
        title('Subsystem Coverage - all subsystems','FontSize',18,'FontWeight','bold')

        % Plot only subsystems with deviation from mean
        keepSubs = (sum(plottingData~=0,2) ~= 0);
        if sum(keepSubs) > 1
            figure;
            h_small = genHeatMap(plottingData(keepSubs,:)',compStruct.subsystems.ID(keepSubs),...
                compStruct.modelIDs,'both','euclidean',color_map,[-1,1]);
            title('Subsystem Coverage','FontSize',18,'FontWeight','bold')

            % Plot enrichment in subsystems with deviation from mean
            figure;
            color_map_bw = [1 1 1;0 0 0];
            h_enriched = genHeatMap(plottingData(keepSubs,:)',compStruct.subsystems.ID(keepSubs),...
                compStruct.modelIDs,'both','euclidean',color_map_bw,[-10^-4,10^-4]);
            title('Subsystem Enrichment','FontSize',18,'FontWeight','bold')
        end
    end

end

% Compare overall reaction structure across all models using a heatmap
field = 'rxns';
fprintf('\n Comparing model reaction correlations \n')

% Create binary matrix of reactions
[id,binary_matrix] = compareModelField(models,field);
compStruct.reactions.IDs = id;
compStruct.reactions.matrix = binary_matrix;

% calculate hamming similarity (1 - Hamming distance) between models. This
% is done in base MATLAB so the Statistics Toolbox is not required: for
% binary columns the agreement fraction equals 1 minus the Hamming distance.
B = double(binary_matrix);
compStruct.structComp = (B'*B + (1-B)'*(1-B)) / size(B,1);
fprintf('*** Done \n\n')
if plotResults == true
    color_map = [ones(100,1) linspace(1,0,100)' linspace(1,0,100)'];
    figure;
    h = genHeatMap(compStruct.structComp,compStruct.modelIDs,compStruct.modelIDs,'both','euclidean',color_map);
    title('Structural Similarity','FontSize',18,'FontWeight','bold')
end

% Compare overall reaction structure across all models using a 3D tSNE (or
% MDS) projection. Both require the Statistics and Machine Learning Toolbox;
% if neither is available the projection is skipped and structCompMap is left
% empty.
fprintf('\n Comparing model reaction structures \n')
proj_coords = [];
axis_labels = {};
if exist('tsne','file') > 0 || exist('mdscale','file') > 0
    rngState = rng;
    restoreRng = onCleanup(@() rng(rngState));
    rng(42) % For consistency
end
if exist('tsne','file') > 0
    proj_coords = tsne(double(binary_matrix'),'Distance','hamming','NumDimensions',3); % 3D
    axis_labels = {'tSNE 1';'tSNE 2';'tSNE 3'};
elseif exist('mdscale','file') > 0
    proj_coords = mdscale(pdist(double(binary_matrix'),'hamming'),3);
    axis_labels = {'MDS 1';'MDS 2';'MDS 3'};
else
    fprintf(['   Skipping low-dimensional projection: requires tsne or ' ...
        'mdscale from the Statistics and Machine Learning Toolbox\n']);
end
compStruct.structCompMap = proj_coords;
fprintf('*** Done \n\n')

% plot structure comparison results
if plotResults == true && ~isempty(proj_coords)
    figure; hold on;
    if ~isempty(groupVector)
        color_data = groupVector;
        if length(groupNames) <= 7
            % "lines" colormap only has 7 unique colors
            color_palette = lines(length(groupNames));
        else
            color_palette = parula(length(groupNames));
        end
        colormap(color_palette);
    else
        color_data = 'k';
    end
    scatter3(proj_coords(:,1),proj_coords(:,2),proj_coords(:,3),35,color_data,'filled');
    view(135,25);  % to make it obvious that it is a 3D plot
    xlabel(axis_labels{1}); ylabel(axis_labels{2}); zlabel(axis_labels{3});
    set(gca,'FontSize',14,'LineWidth',1.25);
    title('Structural Comparison','FontSize',18,'FontWeight','bold')

    % add legend
    if ~isempty(groupVector)
        for i = 1:length(groupNames)
            h(i) = scatter3([],[],[],35,color_palette(i,:),'filled');
        end
        legend(h,groupNames);
    end
end

% Compare model functions by assessing their capacity to perform tasks
if funcCompare == true && ~isempty(taskFile)
    fprintf('\n Checking model performance on specified tasks. \n')
    taskStructure=parseTaskList(taskFile);
    for i = 1:numel(models)
        fprintf('\n Checking model # %.0f \n',i)
        taskReport{i} = checkTasks(models{i},[],false,false,false,taskStructure);
    end

    % Save results
    taskMatrix = zeros(length(taskReport{1}.ok),numel(taskReport));
        for i = 1:numel(taskReport)
            taskMatrix(:,i) = taskReport{i}.ok;
        end
    compStruct.funcComp.matrix = taskMatrix;
    compStruct.funcComp.tasks = taskReport{1}.description;
    fprintf('*** Done \n\n')

    % Plot results
    if plotResults == true
        figure;
        color_map_bw = [1 1 1;0 0 0];
        h_enriched = genHeatMap(taskMatrix,compStruct.modelIDs,...
            taskReport{1}.description,'both','euclidean',color_map_bw,[0,1]);
        title('Functional Comparison - All Tasks','FontSize',18,'FontWeight','bold')

        figure;
        color_map_bw = [1 1 1;0 0 0];
        h_enriched = genHeatMap(taskMatrix(intersect(find(sum(taskMatrix,2)~=numel(models)),find(sum(taskMatrix,2)~=0)),:),...
            compStruct.modelIDs,taskReport{1}.description(intersect(find(sum(taskMatrix,2)~=numel(models)),find(sum(taskMatrix,2)~=0))),...
            'both','euclidean',color_map_bw,[0,1]);
        title('Functional Similarity','FontSize',18,'FontWeight','bold')
    end
end

end

%% Additional Functions

function [id,compMat] = compareModelField(models,field)
    % Generates a list of unique field entries and a matrix quantifying the
    % number of appearances of each field entry in each model

    % get unique list of field entries
    hasfield = cellfun(@(m) isfield(m,field),models);
    id = cellfun(@(m) m.(field),models(hasfield),'UniformOutput',false);
    id = unique(vertcat(id{:}));

    % assemble matrix comparing frequency of each entry in each model
    compMat = zeros(numel(id),numel(models));
    for i = 1:numel(models)
        [~,entryIndex] = ismember(models{i}.(field),id);  % get index of each field entry in the unique id list
        compMat(:,i) = histcounts(entryIndex, 0.5:1:(numel(id)+0.5));  % determine the frequency at which each index appears
    end
end

function [comparison,nElements]=compareOverlap(models,field)
%Counts the elements of a field by the set of models that they occur in. Each
%element is counted once, for the exact set of models that have it.
nModels=numel(models);
hasField=find(cellfun(@(m) isfield(m,field),models));
if isempty(hasField)
    comparison=false(0,nModels);
    nElements=zeros(0,1);
    return
end

elements=repmat({cell(0,1)},nModels,1);
for i=hasField(:)'
    ids=models{i}.(field)(:);
    if strcmp(field,'eccodes')
        %A reaction can have several EC numbers, separated by semicolons
        ids=strtrim(strsplit(strjoin(ids',';'),';'))';
    end
    elements{i}=unique(ids(~cellfun(@isempty,ids)));
end
[universe,~,element]=unique(vertcat(elements{:}));
inModel=false(numel(universe),nModels);
inModel(sub2ind(size(inModel),element(:),repelem((1:nModels)',cellfun(@numel,elements))))=true;

if numel(hasField)<=10
    comparison=false(2^numel(hasField)-1,nModels);
    comparison(:,hasField)=dec2bin(1:2^numel(hasField)-1,numel(hasField))=='1';
else
    comparison=unique(inModel,'rows');
end
%Combinations of most models first, then in the order of the models
[~,order]=sortrows([sum(comparison,2) comparison],'descend');
comparison=comparison(order,:);
nElements=zeros(size(comparison,1),1);
[~,row]=ismember(inModel,comparison,'rows');
for i=row(:)'
    nElements(i)=nElements(i)+1;
end
end

function printList(models,toCheck,nElements)
%To guess how many spaces that are needed to align
firstLen=[];
for i=1:size(toCheck,1)
    label=[];
    I=find(toCheck(i,:));
    for j=1:numel(I)
        label=[label models{I(j)}.id '/'];
    end
    if i==1
        firstLen=numel(label);
    end
    nSpaces=firstLen-numel(label);
    fprintf([label(1:end-1) '  ' repmat(sprintf(' '),1,nSpaces) num2str(nElements(i)) '\n']);
end
end

function h = genHeatMap(data,colnames,rownames,clust_dim,clust_dist,col_map,col_bounds,grid_color)
%genHeatMap  Generate a heatmap for a given matrix of data.
%
% Usage:
%
%   genHeatMap(data,colnames,rownames,clust_dim,clust_dist,col_map,col_bounds,grid_color);
%
% Inputs:
%
% data        Numerical matrix.
%
% colnames    Cell array of data column names.
%
% rownames    Cell array of data row names.
%
% clust_dim   "none" - the data will be plotted as provided (DEFAULT)
%             "rows" - cluster/rearrange the rows based on distance
%             "cols" - cluster/rearrange the columns based on distance
%             "both" - cluster/rearrange rows and columns based on distance
%
% clust_dist  Distance metric to be used for clustering, ignored if
%             clust_dim is "none". Options are the same as those for
%             distance in pdist (for example "euclidean", "hamming" and
%             other metrics).
%             (DEFAULT = "euclidean")
%
% col_map     Colormap, provided as string (for example "parula" or "hot")
%             or an Nx3 RGB matrix of N colors.
%             (DEFAULT = "hot")
%
% col_bounds  A 2-element vector with min and max values, to manually set
%             the bounds of the colormap.
%             (DEFAULT = min/max of data).
%
% grid_color  Color of the grid surrounding the heatmap cells.
%             (DEFAULT = "none")
%
%

% handle input arguments
if nargin < 4 || isempty(clust_dim)
    clust_dim = 'none';
elseif ~ismember(clust_dim,{'none','rows','cols','both'})
    error('%s is not a valid CLUST_DIM option. Choose "none", "rows", "cols", or "both".',clust_dim);
end
if nargin < 5 || isempty(clust_dist)
    clust_dist = 'euclidean';
end
if nargin < 6 || isempty(col_map)
    col_map = 'hot';
end
if nargin < 7 || isempty(col_bounds)
    col_bounds = [min(data(:)),max(data(:))];
end
if nargin < 8
    grid_color = 'none';
end

% perform hierarchical clustering to sort rows/columns (if specified).
% Clustering needs the Statistics and Machine Learning Toolbox (linkage,
% optimalleaforder, pdist); without it the heatmap is drawn unordered.
linkage_method = 'average';
if ~strcmp(clust_dim,'none') && ~(exist('linkage','file') && ...
        exist('optimalleaforder','file') && exist('pdist','file'))
    fprintf(['   Skipping heatmap clustering: requires the Statistics and ' ...
        'Machine Learning Toolbox\n']);
    clust_dim = 'none';
end
if ismember(clust_dim,{'rows','both'})
    L = linkage(data,linkage_method,clust_dist);
    row_ind = optimalleaforder(L,pdist(data,clust_dist));
else
    row_ind = 1:size(data,1);
end
% perform hierarchical clustering to sort columns (if specified)
if ismember(clust_dim,{'cols','both'})
    L = linkage(data',linkage_method,clust_dist);
    col_ind = optimalleaforder(L,pdist(data',clust_dist));
else
    col_ind = 1:size(data,2);
end

% reorder data matrix according to clustering results
sortdata = data(row_ind,col_ind);
sortrows = rownames(row_ind);
sortcols = colnames(col_ind);

% check if data is square matrix with identical row and column names
if (length(colnames) == length(rownames)) && all(strcmp(colnames,rownames))
    % flip data so the diagonal is from upper left to lower right
    sortdata = fliplr(sortdata);
    sortcols = flipud(sortcols);
end

% pad data matrix with zeros (pcolor cuts off last row and column)
sortdata(end+1,end+1) = 0;

% generate pcolor plot
a = axes;
set(a,'YAxisLocation','Right','XTick',[],'YTick', (1:size(sortdata,1))+0.5,'YTickLabels',sortrows);
set(a,'TickLength',[0 0],'XLim',[1 size(sortdata,2)],'YLim',[1 size(sortdata,1)]);
hold on

h = pcolor(sortdata);
set(h,'EdgeColor',grid_color);
set(gca,'XTick', (1:size(sortdata,2))+0.5);
set(gca,'YTick', (1:size(sortdata,1))+0.5);
set(gca,'XTickLabels',sortcols,'YTickLabels',sortrows);
set(gca,'XTickLabelRotation',90);
colormap(col_map);

if ~isempty(col_bounds)
    caxis(col_bounds);
end

end


function c = redblue(m)
%REDBLUE    Shades of red and blue color map
%   REDBLUE(M), is an M-by-3 matrix that defines a colormap.
%   The colors begin with bright blue, range through shades of
%   blue to white, and then through shades of red to bright red.
%   REDBLUE, by itself, is the same length as the current figure
%   colormap. If no figure exists, MATLAB creates one.
%
%   For example, to reset the colormap of the current figure:
%
%             colormap(redblue)
%
%   See also HSV, GRAY, HOT, BONE, COPPER, PINK, FLAG,
%   COLORMAP, RGBPLOT.
if nargin < 1, m = size(get(gcf,'colormap'),1); end

if (mod(m,2) == 0)
    % From [0 0 1] to [1 1 1], then [1 1 1] to [1 0 0];
    m1 = m*0.5;
    r = (0:m1-1)'/max(m1-1,1);
    g = r;
    r = [r; ones(m1,1)];
    g = [g; flipud(g)];
    b = flipud(r);
else
    % From [0 0 1] to [1 1 1] to [1 0 0];
    m1 = floor(m*0.5);
    r = (0:m1-1)'/max(m1,1);
    g = r;
    r = [r; ones(m1+1,1)];
    g = [g; 1; flipud(g)];
    b = flipud(r);
end

c = [r g b];
end
