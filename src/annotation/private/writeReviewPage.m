function writeReviewPage(file,model,cards,decisions,ref)
% writeReviewPage  Write cards to an .html page on which they are decided.
%
% The page is metanetx_review.html with the cards as data. It works without a
% server and saves the decisions as the file that readMNXdecisions reads.
%
% Parameters
% ----------
% file : char
%     name of the .html file.
% model : struct
%     the model, for its id.
% cards : cell
%     one struct per card. All have the fields type, name, content, reason and
%     entries; the page shows further fields per type.
% decisions : table
%     earlier decisions. The page adds the new ones to them.
% ref : struct
%     the reference of loadMNXref, for its version.

data.version=ref.version;
data.model='model';
if isfield(model,'id') && ~isempty(model.id)
    data.model=char(model.id);
end
data.cards=cards;
data.decisions={};
if ~isempty(decisions)
    data.decisions=num2cell(table2struct(decisions));
end
text=strrep(strrep(jsonencode(data),'</','<\/'),'<!--','<\u0021--');
page=fileread(fullfile(fileparts(mfilename('fullpath')),'metanetx_review.html'),'Encoding','UTF-8');
parts=strsplit(page,'/*DATA*/');
fid=fopen(file,'w','n','UTF-8');
if fid<0
    error('RAVEN:writeReviewPage:file','Cannot write %s.',file)
end
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s',parts{1},text,parts{2});
fprintf('Review page with %d cards: %s\n',numel(cards),file);
end
