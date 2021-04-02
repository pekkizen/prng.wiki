
Copyright (c) 2020, Pekka Pulkkinen

Copying and distribution of this article, ideas and source code
are permitted worldwide, without royalty, in any medium, provided
the copyright notice is preserved and a reference to this article is given.

## Approximating the standard uniform distribution by floating point numbers
  
  &nbsp; &nbsp; &nbsp;&nbsp; &nbsp; &nbsp;
  _Floating-point numbers are like fish; they are better safe in thick shoals._ _Thickly packed small floats  
   &nbsp; &nbsp; &nbsp;&nbsp; &nbsp; &nbsp;
    near zero will never
  get caught by any unbiased uniform random float generator._  

### 1. Introduction

[Goualard (2020)](https://hal.archives-ouvertes.fr/hal-02427338/document):
_Software offering the most methods
to compute random integers will almost always provide only one means to obtain
random floats, namely through the division of some random integer by another integer_...
_Many studies are devoted to the analysis of RNGs producing integers; they
are much fewer to consider RNGs producing
floats._

This article presents,

1. how to discretize the _standard uniform distribution_ by floating-point numbers,
2. the concept of the _Complete Uniform Distribution of Floating-point numbers_ in [0, 1),
3. the concept of the _perfect random floating-point number generator_,
4. the _method of Random Bisection_ to draw random numbers from the complete uniform distribution,
5. the modification of _the Random Bisection_ method for rounding "real numbers",
6. the equivalence of _the Random Bisection_ method and the perfect random floating-point number generator,
7. three different rounding methods producing the same result,
8. the effect of rounding in probabilities and distributions and
9. a set of fast functions, which partly or fully implement _the Random Bisection_ method.

The term _float_ is used for both general floating-point number and
the 64-bit [IEEE 754](https://en.wikipedia.org/wiki/IEEE_754)
floating-point number, which is also referenced by _float64_.
A random source of 64 bits unsigned integers by the function Rand64() is
assumed. The functions and code snippets presented are in [Go language](https://golang.org/).

### 2. Floating-point discretization of the continuous uniform distribution in [0, 1)

The uniform distribution of floats in [0, 1) is not a generally well-defined concept.
If every float is given the same probability, the distribution is uniform by definition,
but mostly useless.  The distribution normally wanted is a floating-point
approximation of the  _continuous uniform distribution_ of real random numbers r in [0, 1).
This can be defined
by its _cumulative distribution function (CDF)_

- F(x) = P(r <= x) = x

This distribution is called the _standard uniform distribution_. In a continuous
uniform distribution, a random variable has the same probability
within all subintervals of the same size. Any discretization by floating-point
numbers must approximate this property.

Random numbers k = 1, 2, ... n, each with probability 1/n, can be mapped
to a _discrete uniform distribution_ of random variables f<sub>k</sub> in [0, 1) by

- f<sub>k</sub> = (k-1) / n  &nbsp; &nbsp; &nbsp; f<sub>k</sub> = 0, 1, ... (n-1)/n.

The points f<sub>k</sub> have a CDF

- F(f<sub>k</sub>) = P(f <= f<sub>k</sub>) = f<sub>k+1</sub> &nbsp; &nbsp; for k <= n and f<sub>n+1</sub> = 1

_The probability mass function_ is

- P(f = f<sub>k</sub>) = P(f <= f<sub>k</sub>) - P(f <= f<sub>k-1</sub>) = f<sub>k+1</sub> - f<sub>k</sub> = 1/n
 &nbsp; &nbsp; &nbsp; where P(f <= f<sub>0</sub>) = f<sub>1</sub> = 0

The probability of f<sub>k</sub> is the same as its distance to the next number.
This distribution approximates the standard uniform distribution by
a stepwise cumulative distribution function of equal size steps.
The equivalence P(f = f<sub>k</sub>) =  the space f<sub>k</sub> occupies in the unit interval,
is trivial for an evenly spaced distribution in [0, 1).
For an unevenly spaced distribution, like floating-point numbers, this is
a necessary condition:

- _**Every floating point number in a proper discretization of the standard uniform distribution must have
a probability equal to the space it occupies in [0, 1)**._

This condition doesn't depend on the spacing and [0, 1) can
be divided into subintervals of different, even or uneven, spacings.

In measuring floating-point number distances, the concept of
[_ULP_](https://en.wikipedia.org/wiki/Unit_in_the_last_place)
is generally used.
An ULP means a _Unit of Least Precision_ or a _Unit in the Last Place_.
The gap between two adjacent floats is 1 ULP.
Two adjacent floats differ only in the least significand bit.
ULP is in this article used as a **property of a floating-point number**:

- ULP(f<sub>k</sub>) = f<sub>k+1</sub> - f<sub>k</sub> &nbsp; &nbsp; the distance to the next bigger adjacent float.

In
[Jean-Michel Muller (2005): On the definition of ulp(x)](http://ljk.imag.fr/membres/Carine.Lucas/TPScilab/JMMuller/ulp-toms.pdf), ULP is defined as a property of a real number.
In floating-point rounding, numbers < ULP(f) / 2 from f are rounded to f. If ULP(f) / 2 is exactly between
two adjacent floats rounding is made to the float with '0' at the least significant position,
the is the ties to even rule.

The floats in [0, 1) (excluding subnormals) are exponentially distributed so that

- all the intervals
[1/2<sup>n+1</sup>, 1/2<sup>n</sup>), &nbsp; 0 <= n <= 1021, &nbsp;
have 2<sup>52</sup> evenly spaced adjacent floats with an ULP 1/2<sup>53+n</sup> and

- for all floats, the relative difference
(f<sub>k+1</sub> - f<sub>k</sub>) / f<sub>k</sub> = ULP(f<sub>k</sub>) / f<sub>k</sub>
&nbsp; is in &nbsp; [1/2<sup>53</sup>, 1/2<sup>52</sup>].

The relative difference gives an upper bound on the relative error due to rounding.
The upper end of the interval, 1/2<sup>52</sup>, is called
[machine epsilon](https://en.wikipedia.org/wiki/Machine_epsilon).
The maximum ULP in [0, 1) is 1/2<sup>53</sup> in [1/2, 1).
Most of the floats are near 0 and in [1/2, 1) are only ~0.1% of all the
floats in [0, 1). If the unit distance were 1 kilometer, 98% of the
floats are within the first millimeter.

_**The perfect random floating-point number generator**_ is defined as a
generator, which draws real numbers from the standard uniform distribution
and delivers them through a real number to float converter.
The converter has two selectable modes: round to the nearest and truncate down.
Rounding up would lose zero, which is no option. The truncate down mode
loses the 1, which mostly is wanted. The round to the nearest mode gives
both 0 and 1, but with half of the probability of their neighbors.
This is the best random float generator we ever could have. The round and
truncate modes can be argued.
This generator is referenced by the name _**Perfect generator**_.

 _**The Complete Uniform Distribution of Floating-point numbers in [0, 1)**_
is defined as a distribution, where every float f in [0, 1)
is included and has the probability of ULP(f).
The distribution consists of 1023 linked evenly spaced discrete uniform
distributions. The CDF and probability mass function are

- P(f <= f<sub>k</sub>) = f<sub>k</sub> + ULP(f<sub>k</sub>)
- P(f = f<sub>k</sub>) = ULP(f<sub>k</sub>)

The distribution implements _Perfect generator_ in the truncate mode
and it is the maximal accurate floating-point discretization of
the standard uniform distribution.
However, by most definitions, this discrete distribution itself is not uniform,
because of uneven spacing and unequal probabilities.
The drawing random numbers from this distribution can be adjusted for
rounding, i.e. to implement _Perfect generator_ in the round to nearest mode.

It is simple to draw random numbers from the _Complete Uniform Distribution of Floats_,
even with fast functions.
Here is a kind of a point of view shift: draw numbers from
a uniform distribution of floats vs. compute floats
with the standard uniform distribution.
The concept of uniform distribution of floats in [0, 1) and drawing random numbers from it,
seems to be hard to find anywhere.
[Goualard (2020)](https://hal.archives-ouvertes.fr/hal-02427338/document)
uses expression _to compute floating-point numbers with a standard uniform distribution_.
[Downey (2007)](http://allendowney.com/research/rand/downey07randfloat.pdf)
generates _uniformly-distributed pseudo-random floating-point values in the range [0; 1]_
and chooses _floating-point values in the range such that the
probability that a given value is chosen is proportional to the distance between
it and its two neighbours,_ but don't explain why to choose this way.

### 3. The Random Bisection algoritm

We can draw any length finite approximation of a real number from the standard
uniform distribution by **_Random Bisection_**:

- Divide the interval [0, 1] into two equal length halves. Select either one by random
and repeat with the selected half. Stop when the interval length is less
than the desired accuracy. Return the interval middle value.

The Random Bisection of the real interval [0, 1] is equivalent to selecting random
bits of a binary decimal e.g. 0.011010011.... in [0, 1).
Function **_BinaryToFloat_** implements _the Random Bisection_ for floats using
a long enough random bit sequence provided by the function **_NextBit_**.
_BinaryToFloat_ stops after the interval is one ULP and cannot
be divided anymore. Every float in [0, 1) has a probability to be selected.  

The probability of a returned float is 1/2^bisections. This is
also the ULP of the float, which ensures that the floats returned are from
the _Complete Uniform Distribution of Floats_ in [0, 1). Also from an other
point of view: _Random Bisection_
implemented by functions _BinaryToFloat_ and _NextBit_ define
the _Complete Uniform Distribution of Floats_.

The bit sequence provided by _NextBit_ can be interpreted as a binary decimal
random number starting with an
implicit '0' bit as the whole part: 0.bitsequence e.g. 0.0110... in [0, 1).
_BinaryToFloat_ encodes this to a float by selecting the right half of the interval
with a '1' bit and the left half with a '0' bit. _BinaryToFloat_ implements also
optional rounding of the binary decimal number at the final step when
one of the two adjacent floats must be selected.
Without rounding the smaller float is always selected, which
ensures, that we never get a 1. With rounding the bigger float is selected,
if the next incoming bit is '1'. This brings 1 to the distribution.
The IEEE 754 rounded mean of two adjacent floats cannot be used,
because its last significand bit is always '0' by the ties to even rule.

```Go
//nextBit returns the next bit from the bit sequence//
func NextBit() uint64 {...}

func BinaryToFloat(round bool) float64 {

    left, mean, right := 0.0, 0.5, 1.0
    for {
        if NextBit() == 1 {               // select the right half, big numbers 
            left = mean                
        } else {
            right = mean                   // select the left half, small numbers
        }
        mean = (left + right) / 2

        if mean == left || mean == right { // check if left and right are adjacent floats
            if !round {
                return left                // no rounding, truncate down
            }
            if NextBit() == 1 {          
                return right               // '1' bit -> round up
            }
            return left                    // '0' bit -> round down
        }
    }
}
```

_BinaryToFloat_ can return every float in [0, 1],
e.g. the minimum subnormal positive value 2<sup>-1074</sup> and the zero after that.
This requires a _NextBit_ function capable of generating 1074 sequential random zeros.
A generator capable to produce a zero sequence of length n must have
at least n bits of internal state
[(Vigna)](http://prng.di.unimi.it/). However capable an _unbiased_ pseudo random number generator is, it still
never generates 1074 sequential zeros.

- **_The Random Bisection algorithm without rounding is equivalent to
Perfect generator in the truncate mode._**

- **_The Random Bisection algorithm with rounding is equivalent to Perfect generator
in the round to the nearest mode._**

These claims are obvious from the
_BinaryToFloat_ algorithm and _Perfect generator's_ definition, but still may need a
proper proof.
The equivalence with _Perfect generator_ means, that _the Random Bisection_ is
the maximal accurate algorithm for random floats. All other algorithms
and functions can be faster, but not better approximations.

The Random Bisection can also be regarded as a search algorithm,
which for a given bit sequence key finds the corresponding float.
The bit sequence provides a unique binary search path to the float.
As an algorithm, this binary search by bisection is quite dumb. From the first
'1' bit it does 52 bisections and finally finds its own search key as the significand
bits of the float found. In this regard, _the Random Bisection_
doesn't compute the floats. It just finds the right float and returns it.
The 52 significand bits of the returned float are exact copy from the bit sequence key
and thus have the same randomness.

The Random Bisection algorithm implements a binary decimal to float encoder, but this is
not a necessary interpretation. The same distribution is produced by any
unbiased random binary selection, e.g by flipping a coin. So, also the
concept of real numbers is not necessary.

Function _BinaryToFloat_ is slow for use as a general
random float generator, but it is a useful reference tool in validating other generators' distributions.

### 4. Functions for a uniformly distributed float64 in [0, 1)

[Goualard (2020)](https://hal.archives-ouvertes.fr/hal-02427338/document)
has a case study of implementations in software, which
presents quite unnecessary problems in the current widely used uniform float functions.
One example is Go math/rand Float64, which is documented
_Float64 returns, as a float64, a pseudo-random number in [0.0,1.0)_.
Go Float64 doesn't return a strictly uniformly distributed number.
This would be very easy to fix, but fixing in Go and others would break
the backward compatibility of random streams of standard library functions.
[Here](https://github.com/golang/go/issues/12290) is a discussion of the
Go problem and problems of random uniform floats in general.

The functions presented use Go standard library functions
math.Float64frombits and bits.LeadingZeros64, which are
for brevity referenced here as floatFrombits and leadingZeros.

Mostly library random functions use a discrete uniform distribution of evenly spaced
float in [0, 1). Another approach is to use all or fewer floats in [0, 1) and assign individual
float probabilities so, that the resulting distribution complies with the
uniform discretization spacing condition.

Almost always random floats are made by dividing a random integer by another integer.
Selecting the integer sizes varies, but for 64-bit numbers a simple, fast and recommended
[(e.g. S.Vigna)](http://prng.di.unimi.it/) formula is

```Go
    u = Rand64() >> 11
    f = float64(u) / (1<<53)  
```

_The discrete uniform distribution_ of the floats f is 2<sup>53</sup> equally likely and evenly
spaced values with spacing 1/2<sup>53</sup>:
[0, 1/2<sup>53</sup>, 2/2<sup>53</sup>, ... , (2<sup>53</sup>-1)/2<sup>53</sup>].
In [1/2, 1) they are adjacent floats, every float is included.
These _dyadic rationals_ have a finite and unique float64 representation in [0, 1).
The mapping from u to f is a bijective function with an inverse function

```Go
    u = uint64(f * (1<<53))
```

This **_53-bit divide method_** gives the greatest possible number (2<sup>53</sup>) of evenly
spaced and equally likely floats in [0, 1). For a more accurate distribution, an uneven
spacing must be used in [0, 1/2).

All floats returned from [0, 1/2) have a '0' bit in the least significant position,
which may be a problem in some applications.
All over ratio of '1' bits in the least significant position is 0.25.
The '1'-ratio of the next significant bit is 0.375 and less than 0.5 ratios can be
seen up to the ~10th bit.

An alternative method is to explicitly construct a 64-bit representation of a float64
in [1, 2), take it as a float64 and subtract 1. The number 1023 goes to the exponent bits and
represents an actual exponent 0. The IEEE 754 floating-point format interprets u as a binary
decimal with an implicit '1' bit as the whole part: 1.u is a number in
[1.0, 1.1111...] ~ [1.0, 2.0) in decimal.

```Go  
    u = Rand64() >> 12
    f = floatFrombits(1023 << 52 | u ) - 1
 ```

The formula for f is equivalent to the 52-bit divide f = float64(u) / (1<<52) and
it gives only every second float compared to the 53-bit divide.
All floats given have a '0' in the least significant bit position.  

On the test setup, the explicit method is not faster.
The division by the power of two constant (1<<53) is  a fast operation, which in Go
compiles to the same assembler code as multiplication by the constant 0x1p-53.

The previous methods unnecessarily lose accuracy, if the random uint64 has leading zeros.
The uint64 can have up to 11 leading zeros and still have 53 bits for the full float64 accuracy.
Function **_Float64_64_** is an _extended divide method_, which uses leading zeros to scale down the result.
The 'u == 0' condition checks for 64 leading zeros, because uint64(1 << 64) = 0, which
would return 0/0 = NaN.

```Go
func Float64_64() float64 {
    u := Rand64()
    if u == 0 { return 0 }
    z := uint64(leadingZeros(u))             // z is number of leading zeros in u
    f := float64(u << z >> 11) / (1<<53)     // f goes to [1/2, 1)
    return  f / float64(uint64(1 << z))      // divide by 2^leadingzeros
}
```

Below is a ~20% faster, equivalent function by explicitly building the float.
The division by a non constant 2<sup>zeros</sup> is made by subtracting the number
of zeros from the exponent
part in the 64-bit representation of the float.
The 'u == 0' condition is necessary only if 0 is wanted to the distribution.
Otherwise the smallest number returned is 2<sup>-65</sup>.
The Go library function bits.LeadingZeros64 is a fast function
and it makes Float64_64 a practical choice with
2.6 ns execution time (below) with Rand64() using [xoroshiro128**](http://prng.di.unimi.it/).

```Go
    u := Rand64()
    if u == 0 { return 0 }
    z := uint64(leadingZeros(u)) + 1
    u = u << z                            // skip zeros and the next '1' bit
    return floatFrombits((1023 - z) << 52 | u >> 12)
```

In [2<sup>-12</sup>, 1) the Float64_64 distribution is complete, every float is included.
In [0, 2<sup>-12</sup>) the distribution has 2<sup>52</sup> evenly spaced floats with spacing 2<sup>-64</sup>.
Each leading zero doubles the float density and halves the individual float probability.
Near 1 the individual float probability is 2048 x the probability near 0, but near 0 there are 2048 x more
floats to select in a same length interval.

The all over ratio of '1' bits in the least significant position is 0.499875,
because all floats from [0, 2<sup>-12</sup>) have a '0' as the last significand bit.

The float distribution has a discrete CDF

- F(f<sub>k</sub>) = P(f <= f<sub>k</sub>) = f<sub>k+1</sub>

where f, f<sub>k</sub> and f<sub>k+1</sub> are floats in the distribution and f<sub>k+1</sub> is
the next float to f<sub>k</sub> (or 1).
The probability mass function is

- P(f = f<sub>k</sub>) = f<sub>k+1</sub> - f<sub>k</sub> = Δ<sub>k</sub> where
- Δ<sub>k</sub> is one ULP in [2<sup>-12</sup>, 1) and
- Δ<sub>k</sub> is 2<sup>-64</sup> in [0, 2<sup>-12</sup>)

The probability Δ<sub>k</sub> is a function of the number of leading zeros in the random 64-bit value

- Δ<sub>k</sub> = ULP(f<sub>k</sub>) = 2<sup>-53</sup> x 2<sup>-zeros</sup> &nbsp; &nbsp;&nbsp; &nbsp;
0 <= zeros <= 11

There are inevitably differences between a continuous distribution and a discrete approximation, e.g.  
standard uniform distribution:

- P(x < 0.5) = 0.5
- P(x <= 0.5) = 0.5
- P(x = 0.5) = 0

Float64_64 distribution:

- P(f < 0.5) = 0.5
- P(f <= 0.5) = 0.5 + 2<sup>-53</sup> ~ 0.5000000000000001
- P(f = 0.5) = 2<sup>-53</sup>

In the Float64_64 distribution, every float has a probability equal to the
space (mostly 1 ULP) it occupies in [0, 1). So, the distribution is a
discretization of the standard uniform distribution.

This simple algorithm can produce every float in 99.975% of the length of the unit interval
and the rest 0.025% has an even spacing of 2<sup>-64</sup>.
The spacing 2<sup>-53</sup> near zero and especially the gap [0, 2<sup>-53</sup>) has been criticized.
The spacing 2<sup>-64</sup> puts 2048 floats in the [0, 2<sup>-53</sup>) gap.
The distribution has 6.5 times more floats than the 53-bit divide method.

Function **_Float64_117_** is an extension of Float64_64, and it takes
a single extra uint64  in the case of more than eleven leading zeros, 0.05% of the cases.

```Go
func Float64_117() float64 {
    u := Rand64()
    z := uint64(leadingZeros(u)) + 1
    if z <= 12 {                                  // 99.975% of cases
        return floatFrombits((1023 - z) << 52 | u << z >> 12)
    }
    z--
    u = u << z | Rand64() >> (64 - z)
    return float64(u >> 11) * twoToMinus(53 + z)  // * 2^-(53 + z)
}
```

In [2<sup>-65</sup>, 1) the Float64_117 distribution is complete, every float is included.
In [0, 2<sup>-65</sup>) the distribution has 2<sup>52</sup> evenly spaced floats with spacing 2<sup>-117</sup>.
An accuracy exceeding this is probably never needed. The distribution has 33 times more
floats than the 53-bit divide method.  The ratio of '1' bits in any position
in the significand is not detectable different from 0.5.

Function twoToMinus(n) returns 2<sup>-n</sup> as a float64.
The exponent n must be <= 1022. twoToMinus(n) is equivalent to
floatFrombits((1023 - n) << 52).

```Go
// twoToMinus(n) returns 2^-n as a float64.
func twoToMinus(n uint64) float64 {
    n  = (1023 - n) << 52
    return *(*float64)(unsafe.Pointer(&n))
}
```

Function **_Float64full_** expands the concept of the leading zeros to an arbitrary number of zeros and
implements the complete uniform distribution of all floats in [0, 1). Eleven or less leading zeros
are handled by a single uint64 like in Float64_64. This includes 99.975% of all the cases.

```Go
func Float64full() float64 {
    u := Rand64()
    z := uint64(leadingZeros(u)) + 1
    if z <= 12 {                         // 99.975% of cases
        return floatFrombits((1023 - z) << 52 | u << z >> 12)  
    }
    z--
    exp := uint64(0)
    for u == 0 {
        u = Rand64()
        z = uint64(leadingZeros(u))
        exp += 64
        if exp + z >= 1074 { return 0 }
    }
    u = u << z | Rand64() >> (64 - z)
    exp += z
    if exp < 1022 {
        return floatFrombits((1022 - exp) << 52 | u << 1 >> 12)
    }
    return floatFrombits(u >> (exp - 1022) >> 12) // 2^52 subnormal floats
}
```

The Float64full distribution includes all floats in [0, 1).
Every float f<sub>k</sub> > 0 has probability ULP(f<sub>k</sub>).

Longer random zero sequences simply don't happen even they are not impossible.
It will take 405 years to get only 64 leading random zeros with probability 0.5
if one try takes one nanosecond. In widely used applications or large parallel
simulations, these 64 zeros may happen. But not 128 or more zeros.
Most random number generators don't give long zero sequences anyway.
Only a very small fraction of the floats in the full distribution are ever returned by Float64full.
With a random generator capable to give 1074 zeros, Float64full can return 0,
but with an unbiased generator this never happens.
Drawing 0 (or any a priori fixed number) from the continuous standard uniform distribution
is impossible by definition.

In a standard Go benchmark test loop, the three float functions (64, 117 and full) take practically the same
execution time ~2.6 ns. In the same test loop, the 53-bit divide method takes 1.7 ns.
Timings were run by the standard Go compiler 1.14.3 and i7-1065G7 CPU running benchmarks @ ~3.6 GHz.
We may assume, that in an application Float64_64 with the least code to load is the fastest, but this
can be measured only by profiling the application.

Another full accuracy random float function *random_real.c* is
by [Campbell (2014)](http://prng.di.unimi.it/random_real.c).
Function **_RandomReal_** is random_real.c adapted to Go code.

```Go
func RandomReal() float64 {
    u := Rand64()
    z := uint64(leadingZeros(u))
    exp := uint64(64)
    for u == 0 {
        u = Rand64()
        z = uint64(leadingZeros(u))
        exp += 64
        if exp + z > 1074 + 64 { return 0 }

    }
    u = u << z | Rand64() >> (64 - z)
    return ldexp(float64(u | 1), exp + z)  // float64(u|1) * 2^-(exp + z)
}
```

_RandomReal_ distribution includes all floats in [2<sup>-1022</sup>, 1] and
practically all subnormal floats in [0, 2<sup>-1022</sup>). Or maybe all
subnormals, but this is not simple to test, for now.
From the same random stream, _RandomReal_ and Random Bisecting with
rounding return the same floats in [2<sup>-1024</sup>, 1].
In [0, 2<sup>-1024</sup>) they mostly (98.6%)
return the same float and if not, the difference is not more than one ULP = 2<sup>-1074</sup>.

Float64full with rounding is ~2 x faster than _RandomReal_,
mainly because _RandomReal_ needs two random uint64's.
Actually _RandomReal_ needs two uint64's only every second time, but checking this makes
the function slower. _RandomReal_ uses a significantly
faster special substitution for the Go math.Ldexp function in the exponentiation.
The both ldexp-functions give the same result for normal floats.
For subnormal floats they differ 1 ULP in ~0.1% of the cases.
This ldexp difference doesn't explain the whole difference between
_RandomReal_ and _Random Bisection_ functions.

```Go
// ldexp(f, exp) returns f * 2^-exp as a float64.
func ldexp(f float64, exp uint64) float64 {
    if exp > 1022 {
        f *= 0X1p-1022  // f *= 2^-1022
        exp -= 1022
    }
    return f * twoToMinus(exp)
}
```

Unless we are somehow trying to simulate extremely rare events, ldexp in _RandomReal_ and the condition of handling
subnormal floats in Float64full are not needed. Slightly smaller/faster, especially _RandomReal_, functions could just cut off before 1023 leading zeros.

#### 4.1 Very fast random float64 functions ??? drop this

The time spent producing pseudorandom float64's mainly goes to the generating the random
uint64 values. If we replace the "full" random number generator by a simple
multiplicative congruential pseudorandom number generator mod 2^64, we will
get somethig like:

```Go
func FastFloat64(state *uint64) (next float64) {
    *state *= 0xcb9c59b3f9f87d4d
    return float64(*state >> 11) * 0x1p-53
}
```

In a standard Go bechmark loop FastFloat64 takes 0.85 ns and
Float64 1.4 ns.
The multiplier is picked from the Table 6 in
[Steele and Vigna (2020)](https://arxiv.org/pdf/2001.05304.pdf).
The multiplication by 0x83b5b142866da9d5 is done by modulo 2^64, which the
contemporay CPU's natively do very efficiently. With the 64-bit multiplier
the intermediate product is 128-bit number,
from which 64 high bits and 11 low bits are rejected.
FastFloat64 uses 53 middle bits of 128-bit number, which may or may not
produce 53 good bits for the float64. This is a small
reasearch topic: _find good multipliers for float64 generation_ and
test the results against the other methods. With a simple and not
comprehensive statistical testing the uniform distributions of
the float64 values don't differ between functions FastFloat64 and Float64.

#### 4.2 Modifying functions for rounding

Rounding is relatively simple and cheap to implement in the Float64_x
functions. Below are the base formulas and the corresponding
rounding formulas.

```Go
    u1 = Rand64()                             // we assume here u1 > 0
    z = uint64(leadingZeros(u1))              // z is number of leading zeros
    pow = float64(uint64(1 << z))
    u2 = Rand64()
    u = u1 << z | u2 >> (64 - z)              // u starts with a '1' bit + 63 random bits

    f1 = float64(u >> 11) / (1<<53) / pow     // Extended divide method

    u = u >> 10                               // Extended divide with rounding
    u += 1                                    // add 1 to 54-bit value
    u = u >> 1                                // truncate to 53-bit value
    r1 = float64(u) / (1<<53) / pow

    u = (1022 - z) << 52 | (u << 1 >> 12)     // Explicit method
    f2 = floatFrombits(u)
                                              // Explicit method with rounding
    u = (1022 - z) << 53 | u << 1 >> 11       // u is 11 exponent bits + 53 random bits
    u += 1                                    // add 1 to 64-bit value
    u = u >> 1                                // truncate to 63-bit value
    r2 = floatFrombits(u)
                                              // RandomReal rounding method
    r3 = float64(u | 1) / (1<<64) / pow       // set the last bit of u to 1

    E.g. adapting function Float64_64 for rounding
    without rounding
        return floatFrombits((1023 - z) << 52 | u << z >> 12)
    with rounding
        return floatFrombits((((1023 - z) << 53 | u << z >> 11) + 1) >> 1)

```

The extended divide with rounding takes a 54-bit unsigned integer value,
adds 1 to it and then truncates it to a 53-bit value.
This brings 1 to the distribution with the probability 2<sup>-54</sup>.
In the explicit rounding method, we cannot round only the 52-bit significand
part, because, in the case of all '1' bits, the rounding carries outside of the
52 bits. Therefore a 64-bit representation of the float is formed starting with
the 11 exponent bits, not with a sign bit, and 53 random bits.
A 1 is added to this 64-bit value and in the
all '1' bits case, the adding carries to the exponent bits. The 64-bit value
is then truncated to a 63-bit value by 1 bit right shift and it is now a proper float
representation. With the divide method, the carryover goes properly to the result without
any extra attention.
Rounding slows down Float64_x functions ~10%.

The three rounding methods are equivalent, although they do not look like it.
For all unsigned integers u1 > 0  and any u2, the methods give the same float.
For the same u1 and u2, also _the Random Bisection_ with rounding returns the same float.

- **_The three rounding methods presented implements the Random Bisection with rounding algorithm._**

The first two methods do the rounding explicitly and the _RandomReal_ method
leaves it to the CPU.
Setting the last bit to '1' by (u|1) in _RandomReal_ is essential.
This prevents the IEEE 754 "ties to even" rule rounding downwards
if u ends with a '0' bit.
Another essential point is, that the 64-bit
value u divided by 2<sup>64</sup> starts with a '1' bit and
the result goes to [1/2, 1].
The explicit rounding makes the extended divide rounding faster.

### 5. The Random Bisection algorithm in functions

_BinaryToFloat_ and Float64full are fully equivalent functions, with and without rounding.
In [2<sup>-12</sup>, 1) _BinaryToFloat_ is equivalent to Float64_64 and
in [2<sup>-65</sup>, 1) _BinaryToFloat_ is equivalent to Float64_117.

- _**Functions Float64_64, Float64_117 and Float64full partly or fully implement the Random Bisection algorithm**_.

They are just ~100 x faster software implementations than _BinaryToFloat_.
Also function Float64 implements _the Random Bisection_ in [1/2, 1).

_BinaryToFloat_ with rounding returns the same floats >= 2<sup>-1022</sup> as _RandomReal_
and in [0, 2<sup>-1022</sup>) the difference of the floats is at most one
ULP = 2<sup>-1074</sup>.

- _**Function RandomReal implements the Random Bisection with rounding**_.

This is a somewhat unexpected result considering the way the rounding is done
and only floating-point operations are used.
The other way around:

- _**The Random Bisection with rounding implements the real number to float
process described by**_ [Campbell (2014)](http://prng.di.unimi.it/random_real.c).

In conclusion,
_the Random Bisection_ algorithm is possible to implement as a fast function and
floating-point divide/multiply by powers of two is exact, at least by the amd64 CPU used.

### 6. The effect of rounding

The three different rounding methods in _the Random Bisection_, random_real.c and _Float64fullR_
produce the same numbers and probability distributions.
From the way _the Random Bisection_
do the rounding, it is easy to derive the changed probability mass function and
the cumulative distribution function:  

without rounding

- P(f = f<sub>k</sub>) &nbsp;  = &nbsp; ULP(f<sub>k</sub>)
- P(f <= f<sub>k</sub>) = &nbsp;f<sub>k</sub> + ULP(f<sub>k</sub>)

with rounding

- P(f = f<sub>k</sub>) &nbsp;  = &nbsp; ULP(f<sub>k-1</sub>) / 2 + ULP(f<sub>k</sub>) / 2
- P(f <= f<sub>k</sub>) = &nbsp;f<sub>k</sub> + ULP(f<sub>k</sub>) / 2

The change in the probabilities makes sense.
The probability of f<sub>k</sub> is now the area around it, not after it.
The probability is the same as the probability of getting an f = f<sub>k</sub>
by _Perfect generator_'s round to the nearest mode.

But, ULP(f<sub>k-1</sub>) differs from ULP(f<sub>k</sub>) only at very few points,
where the number of leading zeros change in the random bitstream.
The points are

- 1/2, 1/4, 1/8, ... 2<sup>-1022</sup>.

The points are 2<sup>52</sup> floats apart of each other.
At these points f<sub>k</sub>

- ULP(f<sub>k-1</sub>) = ULP(f<sub>k</sub>) / 2 and
- P(f = f<sub>k</sub>) = ULP(f<sub>k</sub>) / 4 + ULP(f<sub>k</sub>) / 2 = 3/4 x ULP(f<sub>k</sub>)

The rounding takes 1/4 of the probability from these points and the sum of the taken
probability is carried up and assigned to the 1.
The zero is a special case, which probability is halved.
The sum of all the taken probabilities is 2<sup>-54</sup> = probability to get a 1.

The cumulative distribution function is shifted 0.5 ULPs forward.
The probability f <= f<sub>k</sub>  is now the same as the probability
of getting a f <= f<sub>k</sub> by _Perfect generator_'s round to nearest mode.

The distributions at 0.5 are, without rounding

- P(f <= 0.5) = 0.5 + 2<sup>-53</sup>  
- P(f < 0.5) = 0.5
- P(f = 0.5) = 2<sup>-53</sup>  

with rounding

- P(f <= 0.5) = 0.5 + 2<sup>-54</sup>
- P(f < 0.5) = 0.5 - 2<sup>-55</sup>  
- P(f = 0.5) = 2<sup>-54</sup> + 2<sup>-55</sup> ~ 2<sup>-53.4</sup>

#### 6.1 Conclusions of rounding

Interpreting the random bitstream as a binary decimal and properly
rounding it to the nearest floating-point number may feel like
the right thing to do. But we can as well select one of the two
adjacent floats at random and get the same distribution and
probabilities. _Perfect generator_ essentially does this in the round to the nearest mode.

If the rounding is properly done by selecting the bigger one from the two adjacent floats
by the next incoming bit = '1', we get a more accurate binary decimal to
floating-point encoding as a nice bonus, but this is not necessary.
The proper rounding is, however, a simple, cheap and compatible way to do the
selection in different functions.

- **_Rounding a number properly and "rounding" by random produce the same distribution._**

From two adjacent floats, we can select the smaller one or either one
by random. It is not clear, which selection produces better discretization of
the standard uniform distribution. It may feel good to use one more
bit of randomness in the process, but even if this is the proper thing to do,
the differences in the distributions are so tiny, that it's hard to see them affecting anything.
The only effect of rounding is, that it
produces 25% smaller probability for every 2<sup>52</sup>th float, which
are 1022 floats in total or e.g. 64 floats in [2<sup>-64</sup>, 1).
The essential point is, that generator delivers floats with the
right probabilities, but the conceptual model behind calculations may be anything,
as long as it produces the right results.

If the two distributions are regarded as equal, the
rounding methods can be used, if the 1 is wanted into the distribution.
Otherwise, there is no reason to use rounding.

### 7. Conclusions

The presented Complete Uniform Distribution of Floating-point numbers in [0, 1)
is the most accurate floating-point discretization of
the standard uniform distribution of real numbers.
The presented Random Bisection algorithm fully implements this distribution.
The Random Bisection algorithm is efficiently implementable is software.

The methods implementing rounding "a real number" can be used to get the 1
into the distribution.

The core function presented is
Float64_64, which is a small and fast function, an extension of the 53-bit
divide method. At the cost of 1.7 x the 53-bit divide, it can return every float in
99.975% of the length of the unit interval
and near zero it has 2048 x denser distribution than the 53-bit divide.
Extensions of Float64_64, functions Float64_117 and Float64full
can be used for denser or full distribution.
