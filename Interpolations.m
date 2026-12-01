clc; clear; close all;

function y = lagrange(x_i, y_i, x)
  # P_2(x) uses 3 points, P_3(x) uses 4 etc

  n = length(x_i);
  y = 0;

  for i = 1:n
    l = 1;
    for j = 1:n
      if j == i
        continue
      end

      l *= (x-x_i(j)) / (x_i(i) - x_i(j));
    end

    y += y_i(i)*l;
  end
end

function [nev, y] = neville(x_i, y_i, x)
  # There's no point to using this method
  # if you dont't want the value at a specific point, x

  n = length(x_i);
  div_diff = zeros(n, n);
  y = nan;

  for i = 1:n
    nev(i, 1) = y_i(i);
  end

  for i = 2:n
    for j = i:n
      if j == i
        nev(j, i) = ((x-x_i(1))*nev(j, i-1) - (x-x_i(j))*nev(j-1, i-1)) ...
                    / (x_i(j)-x_i(1));
      else
        nev(j, i) = ((x-x_i(j-i+1))*nev(j, i-1) - (x-x_i(j))*nev(j-1, i-1)) ...
                    / (x_i(j)-x_i(j-i+1));
      end
    end
  end

  y = nev(n, n);
end

function [div_diff, y] = divided_difference(x_i, y_i, x)
  n = length(x_i);
  div_diff = zeros(n, n-1);
  y = nan;

  for i = 1:n
    div_diff(i, 1) = y_i(i);
  end

  for i = 2:n
    for j = i:n
      div_diff(j, i) = (div_diff(j, i-1)-div_diff(j-1, i-1)) ...
                     / (x_i(j)-x_i(j-i+1));
    end
  end

  if nargin > 2
    y = y_i(1);

    for i = 2:n
      fact = 1;
      for j = 1:i-1
        fact *= x - x_i(j);
      end

      y += div_diff(i, i)*fact;
    end
  end
end

function [cube, y] = cubic_spline(x_i, y_i, x)
  n = length(x_i);
  h = zeros(1, n-1);
  A = zeros(n, n); A(1, 1) = 1; A(n, n) = 1;
  b = zeros(1, n); b(1) = 0; b(n) = 0;
  cube = zeros(n-1, 4);
  y = nan;

  for i = 1:n
    if i < n
      h(i) = x_i(i+1) - x_i(i);
      cube(i, 1) = y_i(i);

      if i > 1
        b(i) = 3*(y_i(i+1)-y_i(i)) / h(i) - 3*(y_i(i)-y_i(i-1)) / h(i-1);
      end
    end
  end

  for i = 2:n-1
    A(i, i-1) = h(i-1);
    A(i, i) = 2*(h(i-1)+h(i));
    A(i, i+1) = h(i);
  end

  c = A \ transpose(b);

  for i = n-1:-1:1
    cube(i, 2) = (y_i(i+1)-y_i(i)) / h(i) - h(i)*(c(i+1)+2*c(i)) / 3;
    cube(i, 3) = c(i);
    cube(i, 4) = (c(i+1)-c(i)) / (3*h(i));
  end

  if nargin > 2
    y = 0;

    seg = 0;
    while 1
      # To find the segment x belongs in
      if x < x_i(seg+1)
        break
      end
      seg += 1;
    end

    for i = 1:4
      y += cube(seg, i) * (x-x_i(seg))^(i-1);
    end
  end
end

function [herm, y] = hermite(x_i, y_i, y1_i, x)
  n = length(x_i);
  z_i = zeros(1, 2*n);
  herm = zeros(2*n, 2*n-1);
  y = nan;

  for i = 1:2*n
    herm(i, 1) = y_i(ceil(i/2));
    z_i(i) = x_i(ceil(i/2));

    if mod(i, 2) == 0
      herm(i, 2) = y1_i(i/2);
    elseif i == 1
        continue
    else
      herm(i, 2) = (herm(i, 1) - herm(i-1, 1)) / (z_i(i) - z_i(i-1));
    end
  end

  for i = 3:2*n
    for j = i:2*n
      herm(j, i) = (herm(j, i-1)-herm(j-1, i-1)) ...
                 / (z_i(j)-z_i(j-i+1));
    end
  end

  if nargin > 2
    y = y_i(1);

    for i = 2:2*n
      fact = 1;
      for j = 1:i-1
        fact *= x - z_i(j);
      end

      y += herm(i, i)*fact;
    end
  end
end

x_i = [0, 1, 2, 4];
y_i = [1, 3, 9, 33];
y1_i = [2, 5, 6, 8];

printf("Lagrange Polynomial:\n")
value = lagrange(x_i, y_i, 2.5)
printf("\nNeville:\n")
[table, value] = neville(x_i, y_i, 2.5)
printf("\nDivided DIfference:\n")
[table, value] = divided_difference(x_i, y_i, 2.5)
printf("\nCubic Spline:\n")
[table, value] = cubic_spline(x_i, y_i, 2.5)
printf("\nHermite:\n")
[table, value] = hermite(x_i, y_i, y1_i, 2.5)
