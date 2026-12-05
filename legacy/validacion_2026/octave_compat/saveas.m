function saveas(h, fname, varargin)
  % No renderiza (ahorra tiempo); registra la ruta que MATLAB habria escrito
  global SAVEAS_LOG
  SAVEAS_LOG{end+1} = strrep(fname, '\', '/');
end
