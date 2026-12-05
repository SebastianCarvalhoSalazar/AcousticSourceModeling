function h = yline(y, varargin)
  hold on; xl = xlim(); h = [];
  for k = 1:numel(y), h(end+1) = plot(xl, [y(k) y(k)], 'k--'); end
end
