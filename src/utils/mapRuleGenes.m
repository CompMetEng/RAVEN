function grRules=mapRuleGenes(grRules,genes,newGenes)
% mapRuleGenes  Replace gene ids in gene rules.
%
% A gene is everything between spaces and brackets, so only whole gene ids are
% replaced and ids may contain any other character. Each word is looked up
% once: a replacement that equals another gene id is not replaced again.
%
% Parameters
% ----------
% grRules : cell
%     cell array of gene rules.
% genes : cell
%     cell array with the gene ids to replace.
% newGenes : cell
%     cell array with the replacement of each element of genes.
%
% Returns
% -------
% grRules : cell
%     the gene rules, with operators, brackets, spaces and all other gene ids
%     unchanged.
%
% Examples
% --------
%     grRules = mapRuleGenes({'(G1 and G10) or G2'}, {'G1'}, {'YAL001C'});
%     % {'(YAL001C and G10) or G2'}

if isempty(grRules) || isempty(genes)
    return
end
grRules(cellfun(@isempty,grRules))={''};
[uniqueRules,~,ruleIndex]=unique(grRules(:));
[words,between]=regexp(uniqueRules,'[^\s()]+','match','split');
nWords=cellfun(@numel,words);
allWords=[cell(1,0),words{:}];
[isMapped,geneIndex]=ismember(allWords,genes);
allWords(isMapped)=newGenes(geneIndex(isMapped));
last=cumsum(nWords);
for i=find(nWords(:)'>0)
    parts=[between{i};[allWords(last(i)-nWords(i)+1:last(i)),{''}]];
    uniqueRules{i}=[parts{:}];
end
grRules=reshape(uniqueRules(ruleIndex),size(grRules));
end
