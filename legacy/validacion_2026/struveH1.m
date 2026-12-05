function h1 = struveH1(z)
  % Funcion de Struve H1 por integracion numerica:
  % H1(z) = (2z/pi) * int_0^1 sqrt(1-t^2) sin(z t) dt
  t = linspace(0, 1, 4001)'; h1 = zeros(size(z));
  for i = 1:numel(z)
    h1(i) = (2*z(i)/pi) * trapz(t, sqrt(1-t.^2) .* sin(z(i)*t));
  end
end
