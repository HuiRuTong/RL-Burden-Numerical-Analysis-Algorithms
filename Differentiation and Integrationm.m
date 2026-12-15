clc; clear; close all;

function [y_dev_end, y_dev_mid] = three_pt(f, x_i)
  # You should specify the values of x0 + h, x0 + 2h, ... in x_i
  # This assumes that the first element of x_i is the endpoint

  h = x_i(2) - x_i(1);

  y_dev_end = (-3*f(x_i(1))+4*f(x_i(2))-f(x_i(3))) / (2*h);
  y_dev_mid = (f(x_i(3))-f(x_i(1))) / (2*h);
end

function [y_dev_end, y_dev_mid] = five_pt(f, x_i)
  # Similar to three_pt()

  h = x_i(2) - x_i(1);

  y_dev_end = (-25*f(x_i(1))+48*f(x_i(2))-36*f(x_i(3))+16*f(x_i(4))-3*f(x_i(5))) ...
            / (12*h);
  y_dev_mid = (f(x_i(1))-8*f(x_i(2))+8*f(x_i(4))-f(x_i(5))) / (12*h);
end

function y_int = trapezoid(f, a, b, n)
  h = (b-a) / n;
  x_i = linspace(a+h, b-h, n-1); # The book defines x_i as a:h:b
                                 # Since a, b are already included as args
                                 # I think it's redundant
  y_int = h * (f(a)+f(b)) / 2;
  for i = 1:n-1
    y_int += h * f(x_i(i));
  end
end

function y_int = midpoint(f, a, b, n)
  # Who defines the midpoint method like THIS?!
  # You already have the function. USE IT!!

  h = (b-a) / (n+2);
  x_i = linspace(a+h, b-h, n+1);

  y_int = 0;
  for i = 1:n/2+1
    y_int += h * 2 * f(x_i(2*i-1));
  end
end

function y_int = simpson(f, a, b, n)
  # n has to be even
  h = (b-a) / n;
  x_i = linspace(a+h, b-h, n-1);

  y_int = h * (f(a)+f(b)) / 3;
  for i = 1:n/2
    y_int += h * 4 * f(x_i(2*i-1)) / 3;
  end
  for i = 1:n/2-1
    y_int += h * 2 * f(x_i(2*i)) / 3;
  end
end

function [romb, y_int] = romberg(f, a, b, n, method)
  romb = nan(n, n);
  intervals = pow2(0:n);
  y_int = nan;

  for i = 1:n
    for j = i:n
      if i == 1
        romb(j, 1) = method(f, a, b, intervals(j));
        continue
      endif
      romb(j, i) = romb(j, i-1) + (romb(j, i-1) - romb(j-1, i-1)) / (4^(i-1)-1);
    end
  end

  y_int = romb(n, n);
end

printf("Numerical Differentiation:\n")
x_i = [0, 1, 2, 3, 4];
printf("Three Point:\n")
[y_dev_end, y_dev_mid] = three_pt(@sin, x_i(1:3))
printf("\nFive Point:\n")
[y_dev_end, y_dev_mid] = five_pt(@sin, x_i)

printf("\nNumerical Integration:\n")
printf("Composite Trapezoid Rule:\n")
y_int = trapezoid(@sin, 0, pi, 18)
printf("\nComposite Midpoint Rule:\n")
y_int = midpoint(@sin, 0, pi, 18)
printf("\nComposite Simpson Rule:\n")
y_int = simpson(@sin, 0, pi, 18)
printf("\nRomberg w/ Trapezoid:\n")
[romb, y_int] = romberg(@sin, 0, pi, 5, @trapezoid)

