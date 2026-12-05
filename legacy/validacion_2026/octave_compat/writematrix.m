function writematrix(varargin)
  global SAVEAS_LOG; SAVEAS_LOG{end+1} = ['[writematrix] ' strrep(varargin{end}, '\', '/')];
end
