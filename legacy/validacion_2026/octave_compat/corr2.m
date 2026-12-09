function r = corr2(A, B)
  % Compatibilidad: coeficiente de correlacion 2-D (Image Processing Toolbox de MATLAB).
  A = double(A) - mean(double(A(:))); B = double(B) - mean(double(B(:)));
  r = sum(A(:) .* B(:)) / sqrt(sum(A(:).^2) * sum(B(:).^2));
end
