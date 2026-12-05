function s = string(x)
  if ischar(x), s = {x};
  elseif iscell(x), s = x;
  else s = arrayfun(@(v) num2str(v), x, 'UniformOutput', false); end
end
