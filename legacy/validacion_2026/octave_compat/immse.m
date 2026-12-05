function e = immse(a, b)
  e = mean((double(a(:)) - double(b(:))).^2);
end
