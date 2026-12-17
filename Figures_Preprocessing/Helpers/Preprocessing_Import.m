function Preprocessing_Import(src,dst,patterns)
if ~isfolder(src),return;end
if ~isfolder(dst),mkdir(dst);end
for p=patterns
 d=dir(fullfile(src,p{1}));
 for j=1:numel(d)
  target=fullfile(dst,d(j).name);
  if ~exist(target,'file') && ~exist(target,'dir')
   [ok,msg]=copyfile(fullfile(d(j).folder,d(j).name),target); assert(ok,'%s',msg);
  end
 end
end
end
