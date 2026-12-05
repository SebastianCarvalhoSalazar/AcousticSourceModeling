function h = polarplot(th, r, varargin)
  % Octave no tiene polarplot: se usa polar() desplazando r a valores positivos
  r = r - min(r(:)) ; h = polar(th, r);
end
