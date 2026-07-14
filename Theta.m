
function y = Theta(x)

  steepness = 1000000.00;
  steepness = 10^6;
  steepness = 50;

  if x < 0.0,
    y = 0.0;
  else
    y = tanh(steepness*x);
  end

end
