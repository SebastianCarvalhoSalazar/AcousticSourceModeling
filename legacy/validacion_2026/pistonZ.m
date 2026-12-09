function [R1, X1] = pistonZ(ka)
  % Impedancia de radiacion normalizada de un piston en baffle infinito (una cara):
  % R1 = 1 - J1(2ka)/ka,  X1 = H1(2ka)/ka   (Beranek & Mellow 2012)
  x = 2*ka; R1 = 1 - 2*besselj(1, x)./x; X1 = 2*struveH1(x)./x;
end
