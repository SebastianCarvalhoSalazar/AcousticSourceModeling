function h = xline(x, varargin)
  % Compatibilidad MATLAB->Octave: linea vertical
  hold on; yl = ylim(); h = [];
  for k = 1:numel(x), h(end+1) = plot([x(k) x(k)], yl, 'k--'); end
end
