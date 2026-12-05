function y = round(x, n)
  % Compatibilidad: round(x, n) de MATLAB (n decimales) en Octave.
  if nargin < 2
    y = builtin('round', x);
  else
    y = builtin('round', x .* 10.^n) ./ 10.^n;
  end
end
