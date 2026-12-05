function s = append(varargin)
  % Compatibilidad: append() de MATLAB para char, cellstr y la salida del shim string().
  args = cellfun(@(a) cellstr(a), varargin, 'UniformOutput', false);
  n = max(cellfun(@numel, args));
  s = cell(1, n);
  for i = 1:n
    parts = cellfun(@(a) a{min(i, numel(a))}, args, 'UniformOutput', false);
    s{i} = [parts{:}];
  end
  if n == 1, s = s{1}; end
end
