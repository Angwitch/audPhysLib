#include "membranes.hpp"
/*
BESSEL FUNCTION OF THE FIRST AND SECOND KIND ("https://www.boost.org/doc/libs/latest/libs/math/doc/html/math_toolkit/bessel/bessel_first.html")
When x is negative, the order v must be an integer or the result is a domain error. IF the order is an integer then the function is odd for 
odd order and even for even orders, so we reflect to x > 0.
When the ordre v is negative then the refelction formulae can be used to move to v > 0:
	J_{-v}(z) = cos(vpi)J_v(z)-sin(vpi)Y_v(z)
	Y_{-v}(z) = sin(vpi)J_v(z)+cos(vpi)Y_v(z)
If order is an integer, these formulae reduce to
	J_{-n} = (-1)^n J_n
	Y_{-n} = (-1)^n Y_n

M_v(x) is the modulus and theta_v(x) is the phase
	M_v(x) = sqrt(J_v(x)^2 + Y_v(x)^2), theta_v(x) = arctan(Y_v(x)/J_v(x))

When x is large compare to the order v, M_v(x) \approx sqrt(2/(pix)) (Abram and Stegun, Handbook of Mathematics 9.2.19)
	J_v(x) = M_v cos(theta_v)		Y_v(x) = M_v sin(theta_v)

When the order v is an integer the method first relates the result to J0, J1, Y0 and Y1 using Miller's algorithm.
The values for J0, J1, Y0, Y1 are calculated using the rational minimax approximations on root-bracketing intervals
for small |x| and Hankel asymptotic expansion for large |x|. The coefficients are from W.J. Cody, ALGORITHM 715: SPECFUN
 - A Portable FORTRAN Package of Special Function Routines and Test Drivers, ACM Transactions on Mathematical Software, vol 19, 22 (1993).
and J.F. Hart et al, Computer Approximations, John Wiley & Sons, New York, 1968

When x is smaller than machine epsilon, the following approximations can be used for z < epsilon
Y_0(z) = 2/pi (log(z/2)+sigma); z < epsilon
Y_1(z) = z/pi (log(z/2)) - 2/(piz) - z/(2pi)(1-2y)
Y_2    = -(z^2)/(8pi)(3/2 - 2sigma) -4/(piz^2) + z^2/4pi log(z/2)
Y_n(z) = -(n-1)! / pi (z/2)^-n;  z < epsilon and n > 2

When x is small compared to v and v is not an intger, the the following series approximation can be used for Y_v(x)
	Y_v(z) = -(sigma(v)/pi) sum_{k=0}^inf [(-1)^k (z/2)^{2k-v}]/[(1-v)_k k!] - [sigma(-v)cos(vpi)/pi] sum_{k=0}^inf [(-1)^k (z/2)^{2k+v}]/[(v+1)_k k!]

When x is small compated to v, J_v(x) is best computed directly from the series
	J_v(z) = (1/2 z)^v sum_{k=0}^inf [(-1/4 z^2)^k]/[k! sigma{v+k+1}]

In the gneral case we compute J_v and Y_v simultaneously
To get the inital values, let mu = v - floor(v+1/2) then mu is the fractional part of v such that |mu| <= 1/2
The algorithm is called the Steed's methods, which needs two continued fractions as well as the Wronskian:
	W = J_v(z)Y_v(z) - Y_v(z)J_v(z) = Y_v(z)J_{v+1}(z)-J_v(z)Y_{v+1}(z) = 2/(piz)
	CF1: fv = j_{v+1}/J_v = 1 / [2(v+1)/x - 2(v+2)/x - ...]
	CF2: p + iq = [J'_v + iY'_v]/[J_v + iY_v]
				= i/x [(1/2)^2-v^2 (3/2)^2 - v^2]/[2(x+i)+2(x+2i)+...]
Continued fractions are computed using modified lentz method. 
	x > v, CF1 needs O(x) iterations to converge, CF2 converges rapidly
	x <= v, CF1 converges rapidly, CF2 fails to converge when x->0
When x is large (x>2), both continued fractions converge
	J_mu     = +-(W/[q+sigma(p-f_mu)])^{1/2}
	j_{mu+1} = J_mu(mu/x - f_mu)
	Y_mu     = sigma J_mu
	Y_{mu+1} = Y_mu(mu/x - p - q/sigma)
Where
	sigma = [p-f_mu]/q
J_v and Y_mu are then calculated using Miller's algorithm
When x is small (x <= 2), CF2 convergence may fail. The solution is Temme's series:
	Y_mu     = -sum_{k=0}^inf c_k g_k
	Y_{mu+1} = -2/x sum_{k=0}^inf c_k h_k
Where
	c_k = 1/k! (-x^2 /4)^k
g_k and h_k are also computed by recursions, refer to 
N.M. Temme, On the numerical evaluation of the ordinary Bessel function of the second kind, Journal of Computational Physics, vol 21, 343 (1976).
*/
float RectangularMembrane::mode_frequencies(std::size_t m, std::size_t n) {
	return std::sqrt(tension/sigma) * std::sqrt(m*m / (lx*lx) + n*n / (ly*ly));
}

