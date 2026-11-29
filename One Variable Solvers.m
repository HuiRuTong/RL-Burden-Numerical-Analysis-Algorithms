clc; clear; close all;

format long

function fx = f(x)
  # Put your function here
  fx = x - cos(x);
end

function gx = g(x)
  gx = cos(x);
end

function f1x = f1(x)
  f1x = 1 + sin(x);
end

function err = abs_err(x, y)
  err = abs(x-y);
end

function err = rel_err(x, y)
  # x is the n-1 approximation, y is the n
  err = abs(x-y) / y;
end

function [sol, err] = bisection(f, a, b, err_func, N, tol)
  sol = [nan];
  err = [];
  success = 0;

  for i = 1:N
    sol(end+1) = (a+b) / 2;
    err(end+1) = err_func(sol(end-1), sol(end));

    if !isnan(sol(end-1)) && ...
       (err(end) <= tol || abs(f(sol(end))) <= tol)
      success = 1;
      break
    end

    if f(sol(end))*f(a) > 0
      a = sol(end);
    else
      b = sol(end);
    end
  end
  sol(1) = [];

  if !success
    printf("Convergence not reached!\n")
  end
end

function [sol, err] = fixed_point(g, init, err_func, N, tol)
  # p is the solution of f: g(p) = p

  sol = [init];
  err = [];
  success = 0;

  for i = 1:N
    sol(end+1) = g(sol(end));
    err(end+1) = err_func(sol(end-1), sol(end));

    if err(end) <= tol
      success = 1;
      break
    end
  end

  if !success
    printf("Convergence not reached!\n")
  end
end

function [sol, err] = newton(f, f1, init, err_func, N, tol)
  # f1 is the derivative of f
  # Done this way because the course doesn't cover symbolic differentiation

  sol = [init];
  err = [];
  success = 0;

  for i = 1:N
    sol(end+1) = sol(end) - f(sol(end)) / f1(sol(end));
    err(end+1) = err_func(sol(end-1), sol(end));

    if err(end) <= tol
      success = 1;
      break
    end
  end

  if !success
    printf("Convergence not reached!\n")
  end
end

function [sol, err] = secant(f, init_1, init_2, err_func, N, tol)
  sol = [init_1, init_2];
  err = [];
  success = 0;

  for i = 1:N
    sol(end+1) = sol(end) - f(sol(end))*(sol(end)-sol(end-1)) ...
                          / (f(sol(end))-f(sol(end-1)));
    err(end+1) = err_func(sol(end-1), sol(end));

    if err(end) <= tol
      success = 1;
      break
    end
  end

  if !success
    printf("Convergence not reached!\n")
  end
end

function [sol, err] = false_pos(f, init_1, init_2, err_func, N, tol)
  sol = [init_1, init_2];
  err = [];
  success = 0;

  a = sol(end-1);
  b = sol(end);
  for i = 1:N
    sol(end+1) = b - f(b)*(b-a) / (f(b)-f(a));
    err(end+1) = err_func(sol(end-1), sol(end));

    if err(end) <= tol || abs(f(sol(end))) <= tol
      success = 1;
      break
    end

    if f(sol(end))*f(b) < 0
      a = b;
    end
    b = sol(end);
  end

  if !success
    printf("Convergence not reached!\n")
  end
end

N = 100;  # Max number of iterations
tol = 1e-9; # Error tolerance

printf("Bisection:\n")
[sol, err] = bisection(@f, 1/2, pi/4, @abs_err, N, tol)
printf("\nFixed Point:\n")
[sol, err] = fixed_point(@g, pi/4, @abs_err, N, tol)
printf("\nNewton:\n")
[sol, err] = newton(@f, @f1, pi/4, @abs_err, N, tol)
printf("\nSecant:\n")
[sol, err] = secant(@f, 1/2, pi/4, @abs_err, N, tol)
printf("\nFalse Position:\n")
[sol, err] = false_pos(@f, 1/2, pi/4, @abs_err, N, tol)
