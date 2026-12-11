# include <cstdlib>
# include <iostream>
# include <iomanip>
# include <cmath>
# include <ctime>
# include <fstream>

using namespace std;

# include "../../include/rom/ihs.h"

//****************************************************************************80

int i4_uniform_ab ( int a, int b, int &seed )

//****************************************************************************80
//
//  Purpose:
//
//    I4_UNIFORM_AB returns a scaled pseudorandom I4 between A and B.
//
//  Discussion:
//
//    The pseudorandom number should be uniformly distributed
//    between A and B.
//
//  Licensing:
//
//    This code is distributed under the GNU LGPL license. 
//
//  Modified:
//
//    02 October 2012
//
//  Author:
//
//    John Burkardt
//
//  Reference:
//
//    Paul Bratley, Bennett Fox, Linus Schrage,
//    A Guide to Simulation,
//    Second Edition,
//    Springer, 1987,
//    ISBN: 0387964673,
//    LC: QA76.9.C65.B73.
//
//    Bennett Fox,
//    Algorithm 647:
//    Implementation and Relative Efficiency of Quasirandom
//    Sequence Generators,
//    ACM Transactions on Mathematical Software,
//    Volume 12, Number 4, December 1986, pages 362-376.
//
//    Pierre L'Ecuyer,
//    Random Number Generation,
//    in Handbook of Simulation,
//    edited by Jerry Banks,
//    Wiley, 1998,
//    ISBN: 0471134031,
//    LC: T57.62.H37.
//
//    Peter Lewis, Allen Goodman, James Miller,
//    A Pseudo-Random Number Generator for the System/360,
//    IBM Systems Journal,
//    Volume 8, Number 2, 1969, pages 136-143.
//
//  Parameters:
//
//    Input, int A, B, the limits of the interval.
//
//    Input/output, int &SEED, the "seed" value, which should NOT be 0.
//    On output, SEED has been updated.
//
//    Output, int I4_UNIFORM, a number between A and B.
//
{
  int c;
  const int i4_huge = 2147483647;
  int k;
  float r;
  int value;

  if ( seed == 0 )
  {
    cerr << "\n";
    cerr << "I4_UNIFORM_AB - Fatal error!\n";
    cerr << "  Input value of SEED = 0.\n";
    exit ( 1 );
  }
//
//  Guarantee A <= B.
//
  if ( b < a )
  {
    c = a;
    a = b;
    b = c;
  }

  k = seed / 127773;

  seed = 16807 * ( seed - k * 127773 ) - k * 2836;

  if ( seed < 0 )
  {
    seed = seed + i4_huge;
  }

  r = ( float ) ( seed ) * 4.656612875E-10;
//
//  Scale R to lie between A-0.5 and B+0.5.
//
  r = ( 1.0 - r ) * ( ( float ) a - 0.5 ) 
    +         r   * ( ( float ) b + 0.5 );
//
//  Use rounding to convert R to an integer between A and B.
//
  value = round ( r );
//
//  Guarantee A <= VALUE <= B.
//
  if ( value < a )
  {
    value = a;
  }
  if ( b < value )
  {
    value = b;
  }

  return value;
}
//****************************************************************************80

int *ihs ( int dim_num, int n, int d, int &seed )

//****************************************************************************80
//
//  Purpose:
//
//    IHS implements the improved distributed hypercube sampling algorithm.
//
//  Discussion:
//
//    N Points in a DIM_NUM dimensional Latin hypercube are to be selected.
//
//    Each of the DIM_NUM coordinate dimensions is discretized to the values
//    1 through N.  The points are to be chosen in such a way that
//    no two points have any coordinate value in common.  This is
//    a standard Latin hypercube requirement, and there are many
//    solutions.
//
//    This algorithm differs in that it tries to pick a solution
//    which has the property that the points are "spread out"
//    as evenly as possible.  It does this by determining an optimal
//    even spacing, and using the duplication factor D to allow it
//    to choose the best of the various options available to it.
//
//  Licensing:
//
//    This code is distributed under the GNU LGPL license.
//
//  Modified:
//
//    10 April 2003
//
//  Author:
//
//    John Burkardt
//
//  Reference:
//
//    Brian Beachkofski, Ramana Grandhi,
//    Improved Distributed Hypercube Sampling,
//    American Institute of Aeronautics and Astronautics Paper 2002-1274.
//
//  Parameters:
//
//    Input, int DIM_NUM, the spatial dimension.
//
//    Input, int N, the number of points to be generated.
//
//    Input, int D, the duplication factor.  This must
//    be at least 1.  A value of 5 is reasonable.
//
//    Input/output, int &SEED, a seed for the random number generator.
//
//    Output, int IHS[DIM_NUM*N], the points.
//
{
  int *avail;
  int best;
  int count;
  double dist;
  int i;
  int j;
  int k;
  int *list;
  double min_all;
  double min_can;
  double opt;
  int *point;
  int point_index;
  const double r8_huge = 1.0E+30;
  int *x;

  avail = new int [ dim_num * n ];
  list = new int [ d * n ];
  point = new int [ dim_num * d * n ];
  x = new int[dim_num*n];

  opt = ( ( double ) n ) /
    pow ( ( double ) n, ( double ) ( 1.0 / ( double ) dim_num ) );
//
//  Pick the first point.
//
  for ( i = 0; i < dim_num; i++ )
  {
    x[i+(n-1)*dim_num] = i4_uniform_ab ( 1, n, seed );
  }
//
//  Initialize AVAIL,
//  and set an entry in a random row of each column of AVAIL to N.
//
  for ( j = 0; j < n; j++ )
  {
    for ( i = 0; i < dim_num; i++ )
    {
      avail[i+j*dim_num] = j + 1;
    }
  }

  for ( i = 0; i < dim_num; i++ )
  {
    avail[i+(x[i+(n-1)*dim_num]-1)*dim_num] = n;
  }
//
//  Main loop:
//  Assign a value to X(1:M,COUNT) for COUNT = N-1 down to 2.
//
  for ( count = n - 1; 2 <= count; count-- )
  {
//
//  Generate valid points.
//
    for ( i = 0; i < dim_num; i++ )
    {
      for ( k = 0; k < d; k++ )
      {
        for ( j = 0; j < count; j++ )
        {
          list[j+k*count] = avail[i+j*dim_num];
        }
      }

      for ( k = count*d - 1; 0 <= k; k-- )
      {
        point_index = i4_uniform_ab ( 0, k, seed );
        point[i+k*dim_num] = list[point_index];
        list[point_index] = list[k];
      }
    }
//
//  For each candidate, determine the distance to all the
//  points that have already been selected, and save the minimum value.
//
    min_all = r8_huge;
    best = 0;

    for ( k = 0; k < d * count; k++ )
    {
      min_can = r8_huge;

      for ( j = count; j < n; j++ )
      {

        dist = 0.0;
        for ( i = 0; i < dim_num; i++ )
        {
          dist = dist + ( point[i+k*dim_num] - x[i+j*dim_num] )
                      * ( point[i+k*dim_num] - x[i+j*dim_num] );
        }
        dist = sqrt ( dist );

        if ( dist < min_can )
        {
          min_can = dist;
        }
      }

      if ( fabs ( min_can - opt ) < min_all )
      {
        min_all = fabs ( min_can - opt );
        best = k;
      }

    }

    for ( i = 0; i < dim_num; i++ )
    {
      x[i+(count-1)*dim_num] = point[i+best*dim_num];
    }
//
//  Having chosen X(*,COUNT), update AVAIL.
//
    for ( i = 0; i < dim_num; i++ )
    {
      for ( j = 0; j < n; j++ )
      {
        if ( avail[i+j*dim_num] == x[i+(count-1)*dim_num] )
        {
          avail[i+j*dim_num] = avail[i+(count-1)*dim_num];
        }
      }
    }
  }
//
//  For the last point, there's only one choice.
//
  for ( i = 0; i < dim_num; i++ )
  {
    x[i+0*dim_num] = avail[i+0*dim_num];
  }

  delete [] avail;
  delete [] list;
  delete [] point;

  return x;
}
