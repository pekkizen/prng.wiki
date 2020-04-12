Copyright (c) 2020, Pekka Pulkkinen

Copying and distribution of this article, ideas and source code
are permitted worldwide, without royalty, in any medium, provided
the copyright notice is preserved and a reference to this article is given.

Generating uniform random floating-point numbers
Introduction
This article presents,

How to approximate the standard uniform distribution by an unevenly spaced discrete distribution.
The concept of complete uniform distribution of floating-point numbers in [0, 1).
The method of random bisection to draw random numbers from this distribution.
The modification of the random bisection method for rounding "real numbers".
Three different rounding algorithms producing the same result.
The effect of rounding in probabilities and distributions.
A set of fast functions, which partly or fully implements the random bisection method.
This article is not organized well.

The term float is used for both general floating-point number and the 64-bit IEEE 754 floating point number, which is also referenced by float64. A random source of 64 bits unsigned integers by the function Uint64() is assumed. The functions presented are in Go language. The package prng of the original functions is github.com/pekkizen/prng.

The uniform distribution in [0, 1)
The uniform distribution of floats in [0, 1) is not a generally well-defined concept. If every float is given a same probability, the distribution is uniform by definition, but quite useless. The distribution normally wanted is a floating point approximation of the continuous uniform distribution of real random numbers r in [0, 1). This can be defined by its cumulative distribution function (CDF)

F(x) = P(r <= x) = x
This distribution is called the standard uniform distribution. In a continuos uniform distribution a random variable has the same probability within all subintervals of the same size.

Random numbers k = 1, 2, ... n, each with probability 1/n, can be mapped to a discrete uniform distribution of random variables fk in [0, 1) by

fk = (k-1) / n       fk = 0, 1, ... (n-1)/n.
The points fk have a CDF

F(fk) = P(f <= fk) = fk+1     for k <= n and fn+1 = 1
The probability of a single fk is

P(f = fk) = P(f <= fk) - P(f <= fk-1) = fk+1 - fk = 1/n       where P(f <= f0) = f1 = 0
The probability of fk is the same as its distance to the next number. This distribution approximates the standard uniform distribution by a stepwise cumulative distribution function of equal size steps. The distance = probability is the space fk occupies in the unit interval. This is trivial for an evenly spaced distribution. For an unevenly spaced distribution, eg. floating point numbers, this is a necessary condition. Every number in a proper discrete approximation of the standard uniform distribution must have a probability equal to the space it occupies in [0, 1).
This condition doesn't depend on the spacing and [0, 1) can be divided to subintervals of different, even or uneven, spacings.

In measuring floating point number distances, the concept of ULP is generally used. An ULP means a unit of least precision or a unit in the last place. The gap between two adjacent floats is 1 ULP. Two adjacent floats differ only in the least significand bit.
ULP is in this article used as a property of a floating-point number:

ULP(fk) = fk+1 - fk     the distance to next bigger adjacent float.
In floating-point rounding, numbers within ULP(f) / 2 from f are rounded to f. For those interested in ULPs: Jean-Michel Muller (2005): On the definition of ulp(x), where ULP is defined as a property of a real number.

The floats in [0, 1) (excluding subnormals) are exponentially distributed so that

all the intervals [1/2k+1, 1/2k),   0 <= k <= 1021, have 252 evenly spaced adjacent floats with an ULP 1/253+k.
These intervals are also called binade's, within which all floats have a same exponent in the IEEE 754 representation. The maximum ULP in [0, 1) is 1/253 in [1/2, 1). Most of the floats are near 0 and in [1/2, 1) are only ~0.1% of all the floats in [0, 1).

The distribution of the floats in [0, 1) transforms into a statistical distribution by assigning a probability to every float. The complete uniform distribution of floating-point numbers in [0, 1) is defined as a distribution, where every float f in [0, 1) is included and has the probability ULP(f). The distribution consists of 1023 linked evenly spaced discrete uniform distributions. The distribution can be regarded as the floating-point number system equivalent to the standard uniform distribution of real numbers. However, by most definitions this discrete distribution is not uniform, because of uneven spacing and unequal probabilities.

The connection to the continuous standard uniform distribution is: A real random number from the continuous standard uniform distribution has the probability ULP(f) to be within interval [f, f + ULP(f)], from where it gets rounded down to f.

It is simple to draw random numbers from the complete uniform distribution of floats, even with fast functions. Here is a kind of point of view shift: drawing numbers from a uniform distribution of floats vs. computing floats with the standard uniform distribution. The concept of uniform distribution of floats in [0, 1) and drawing random numbers from it, seems to be hard to find anywhere. The "producing random floats" is mostly described as to somehow compute a uniform real number in [0, 1) and then round it to a floating-point number. The drawing random numbers from the complete uniform distribution of floats can be adjusted for "rounding a real number".

Goualard (2020) uses expression to compute floating-point numbers with a standard uniform distribution. Producing floats: software offering the most methods to compute random integers will almost always provide only one means to obtain random floats, namely through the division of some random integer by another integer. The overall situation: Many studies are devoted to the analysis of RNGs producing integers; they are much fewer to consider RNGs producing floats, and we are not aware of other works considering the structure of the floats produced at the bit level.

Downey (2007) generates uniformly-distributed pseudo-random floating-point values in the range [0; 1] and chooses floating-point values in the range such that the probability that a given value is chosen is proportional to the distance between it and its two neighbors, but don't explain why to choose this way.

Goualard (2020) has a case study of implementations in software, which presents quite unnecessary problems in the current widely used uniform float functions. One example is Go math/rand Float64, which is documented Float64 returns, as a float64, a pseudo-random number in [0.0,1.0). Go Float64 doesn't return a strictly uniformly distributed number.

Functions for a uniformly distributed float64 in [0, 1)
Generally, library random functions use a discrete uniform distribution of evenly spaced float values in [0, 1). The maximum number of floats is 253 with spacing 2-53. An other approach is to use all or less floats in [0, 1) and assign individual float probabilities so, that the resulting distribution implements the uneven discrete uniform distribution condition.

Almost always random floats are made by dividing a random integer by another integer. Selecting the integer sizes varies, but for 64-bit numbers a simple, fast and working formula is

    n = Uint64() >> 11
    f = float64(n) / (1 << 53)  
The discrete uniform distribution of the floats f is 253 equally likely and evenly spaced values with spacing 1/253: [0, 1/253, 2/253, ... , (253-1)/253]. In [1/2, 1) they are adjacent floats, every float is included. These dyadic rationals have a finite and unique float64 representation in [0, 1).

The mapping from n to f is a bijective function with an inverse function

    n = uint64(f * (1 << 53))
This 53-bit divide method gives the greatest possible number (253) of evenly spaced and equally likely floats in [0, 1). For a more accurate distribution, an uneven spacing must be used.

An alternative method is to explicitly construct a 64-bit representation of a float64 in [1, 2), take it as a float64 and subtract 1. The number 1023 goes to the exponent bits and represents an actual exponent 0. The IEEE 754 floating-point format interprets n as a binary decimal with an implicit '1' bit as the whole part: 1.n is a number in [1.0, 1.1111...] ~ [1.0, 2.0) in decimal.

    n = Uint64() >> 12
    f = math.Float64frombits(1023 << 52 | n ) - 1 
The formula for f is equivalent to 52-bit divide f = float64(n) / (1 << 52) and gives only every second float compared to the 53-bit divide. On the test setup the explicit method is not faster. The division by power of two (1 << 53) is a fast operation, which takes the same time as the multiplication by the constant 1.0 / (1 << 53), which gives the same result.

The previous methods unnecessarily lose accuracy, if the random uint64 has leading zeros. The uint64 can have up to 11 leading zeros and still have 53 bits for the full float64 accuracy. Function Float64_64 uses leading zeros (< 11) and the following '1' bit to select an evenly spaced float interval and the rest 52 bits as the float significand bits. If leading zeros >= 11, a float from an evenly spaced distribution in [0, 2-11) is returned.

func Float64_64(urand uint64) float64 {

    zeros := uint64(bits.LeadingZeros64(urand))
    if zeros > 10 { 
        return float64(urand) / (1<<64)             // the result is in [0, 2^-11)
    }                                                
    f := float64((urand << zeros) >> 11) / (1<<53)  // f goes to [1/2, 1)
    return f / float64(uint64(1 << zeros))          
}                                                   
In [2-12, 1) the Float64_64 distribution is complete, every float is included. In [0, 2-12) the distribution has 252 evenly spaced floats with spacing 2-64. Each leading zero doubles the float density and halves the individual float probability. Near 1 the individual float probability is 2048 x the probability near 0, but near 0 there are 2048 x more floats to select in a same length interval. The probabilities and distributions below are given for a floating-point number f. The context to real numbers is discussed in the section Effects of rounding.

The float distribution has a discrete CDF

F(fk) = P(f <= fk) = fk+1
where f, fk and fk+1 are floats in the distribution and fk+1 is the next float to fk (or 1). The single float point probability is

P(f = fk) = fk+1 - fk = Δk where
Δk is one ULP in [2-12, 1) and
Δk is 2-64 in [0, 2-12)
There are inevitably differences between a continous and a discrete distribution, eg.

P(x < 0.5) = 0.5 for standard uniform distribution
P(x <= 0.5) = 0.5 for standard uniform distribution
P(f < 0.5) = 0.5 for Float64_64
P(f <= 0.5) = 0.5 + 2-53 ~ 0.5000000000000001 for Float64_64
In any case, for all fk in the distribution

P(f <= fk) + P(f > fk) = 1 and
P(f < fk) + P(f >= fk) = 1
In the Float64_64 distribution every float has a probability equal to the space (mostly 1 ULP) it occupies in [0, 1). So, the distribution is approximation of the standard uniform distribution.

This simple algorithm can produce every float (is complete) in 99.975% of the length of the unit interval and the rest 0.025% has an even spacing of 2-64. The spacing 2-53 near zero and especially the gap [0, 2-53) has been criticized. The spacing 2-64 puts 2048 floats in the [0, 2-53) gap.

The Go library function bits.LeadingZeros64 is a fast intrinsic (amd64) and it makes Float64_64 a real choice with 2.7 ns execution time, random number generation (xoroshiro128**) included. This 2.7 ns version is slightly modified and can be found in the package prng xoro.go file. Float64_64 is two times slower than the 53-bit divide, but it has 6.5 times more floats to give. Package prng has function Float64_64R, which is Float64_64 modified to rounding.

Function Float64_1024 expands the leading zeros concept to an arbitrary number of zeros and implements the uniform distribution of all the normal floats in [0, 1).

func Float64_1024() float64 {
    hi := Uint64()
    if hi >= 1<<52 {  //99.95% of cases 
        return Float64_64(hi)
    } 
    pow := 1.0
    for hi == 0 { 
        hi = Uint64() 
        pow *= 1<<64
    } 
    lo := x.Uint64()
    zeros := uint64(bits.LeadingZeros64(hi))
    hi = (hi << zeros) | (lo >> (64 - zeros))
    f := float64(hi >> 11) / (1<<53)                // f goes to [1/2, 1)
    return  f / (pow * float64(uint64(1 << zeros))) // divide by 2^all_zeros
}
The Float64_1024 outcome distribution covers 99.988% of all the floats in [0, 1). The smallest nonzero number returned is 2-1024 (5.6e-309). This is an IEEE 754 subnormal float64 and in (0, 2-1024) there are 250 subnormals more, which Float64_1024 misses from the full range of floats in [0, 1). Every float (>= 2-1024) has probability equal to its ULP.

After 21024 leading zeros the divider variable pow just overflows to +inf and Float64_1024 returns zeros. These longer random zero sequences simply don't happen even they are not impossible. It will take 405 years to get only 64 leading random zeros with probability 0.5, if one try takes one nanosecond. In widely used applications or large parallel simulations these 64 zeros are likely to happen. But not 128 or more zeros.

Float64_1024 is a fast ~3 ns function, because 99.95% of cases are handled by Float64_64. A specific function for 128 bits seems to be not simpler or faster.
Package prng has function Float64_1024R, which is Float64_1024 modified to rounding.

An other implementation of a full accuracy random float function random_real.c is presented by Campbell (2014). This function is equivalent to Float64_1024R. At the end of the next section Random_real.c is compared to the random bisection. A Go implementation, function RandomReal, is in the package prng xoro.go file. RandomReal is modified to faster Go code, but Float64_1024R is still ~2.7 x faster, mainly because RandomReal needs a second random uint64 already for a single leading zero.

Random bisection
We can draw an any length finite approximation of a real number from the standard uniform distribution by random bisection:

Split the interval [0, 1) into two equal length halves. Select either one by random and repeat with the selected half. Stop when the interval length is less than desired accuracy. Return the interval middle value.
Float64Bisect implements the random bisection for floats and an arbitrary length random bit sequence. It stops after the interval is one ULP and cannot be splitted anymore. Every float in [0, 1) has a possibility to be selected. The probability of a returned float is 1/2^bisections. This is also the ULP of the float, which ensures that the floats returned are from the complete uniform distribution of floats in [0, 1).

The bit sequence provided by Uint64() can be interpreted as a binary desimal random number starting with an implicit '0' bit as the whole part: 0.bitsequence eg. 0.0110... in [0, 1). Float64Bisect encodes this to a float64 by selecting the right half of the interval with a '1' bit and the left half with a '0' bit. Float64Bisect implements also optional rounding of the binary desimal number at the final step, when one of two adjacent floats must be selected. Without rounding the smaller float is always selected, which ensures, that we never get a 1. With rounding the bigger one is selected, if the next incoming bit is '1'. This brings 1 to the distribution.

func Float64Bisect(round bool) float64 {
	
    left, mean, right := 0.0, 0.5, 1.0
    for {
        u := Uint64()
        for b := 0; b < 64; b++ {
            
            if u & (1<<63) != 0 {         // take the leftmost bit of u
                left = mean               // '1' bit -> take the right half, big numbers					
            } else {
                right = mean              // '0' bit -> take the left half, small numbers					
            }
            u <<= 1                       // shift u one bit to the left
            mean = (left + right) / 2
            if mean == left || mean == right { // right - left = 1 ULP
                if !round {
                    return left                // no rounding
                }
                if b == 63 {
                    u = x.Uint64()
                }
                if u & (1<<63) != 0 {          
                    return right                // '1' bit -> round up								
                } 
                return left
            }
       }   
    }   
}
Float64Bisect can return every float in [0, 1), eg. the minimum subnormal positive value 2-1074 and the zero after that.

In the interval [2-12, 1) Float64Bisect returns the same float as Float64_64 and in the interval [2-1024, 1) it returns the same float as Float64_1024. Expressed as another way: Functions Float64_64 and Float64_1024 are implementations of the random bisection algoritm. They are much more efficient software implementations than Float64Bisect, but also partial implementations within the intervals above.

Float64Bisect with rounding returns the same float as random_real.c. So, function random_real.c implements the random bisection with rounding algoritm. This is a somewhat unexpected result considering the very different algorithms and the ways rounding are done. The other way around, Float64Bisect with rounding implements the real number to float process described by Campbell.

The random bisection can also be regarded as a search algorithm, which for a given bit sequence key finds the corresponding float. The bit sequence provides a unique binary search path to the float. As an algorithm this binary search by bisection is quite dumb. From the first '1' bit it does 52 bisects and finally finds its own search key as the significand bits of the float found. The random bisection is slow (250 ns) for use as a general random number generator, but useful in testing other generators distributions.

The effect of rounding
The perfect random float generator is a generator, which draws real numbers from the standard uniform distribution and delivers them through a real number to float converter. The converter has the two modes: round to the nearest and truncate down.

The three different rounding methods in the random bisection, random_real and Float64_1024R produce the same numbers and probability distributions. From the way the random bisection do the rounding, it is easy to derive the changed individual probabilities and the cumulative distribution function:

without rounding

P(f = fk)   =   ULP(fk)
P(f <= fk) =  fk + ULP(fk)
with rounding

P(f = fk)   =   ULP(fk-1) / 2 + ULP(fk) / 2
P(f <= fk) =  fk + ULP(fk) / 2
The change in the probabilities make sense. The probability of fk is now the area around it, not after it. The probability is the same as the probability of getting a f = fk by the perfect random float generator's round mode.

But, ULP(fk-1) differs from ULP(fk) only at very few points, where the number of leading zeros change in the the random bit stream. The points are

1/2, 1/4, 1/8, ... 2-1022 and 0.
The points are 252 floats apart of each other. At these points fk

ULP(fk-1) = ULP(fk) / 2 and
P(f = fk) = ULP(fk) / 4 + ULP(fk / 2 = 3/4 x ULP(fk)
The rounding takes 1/4 of the probability from these points and the sum of the taken probability is carried up and given to the number 1. Which is unfair and we don't like the number 1, which fortunately gets only half of the probability compared to the nearest neighbour. The zero is a special case, which probability (2-1075) is halved. The sum of all the taken probabilities is 2-54 = probability to get a 1.

The cumulative distribution function is shifted 0.5 ULPs forward. The probability f <= fk is now the same as the probability of getting a f <= fk by the perfect random float generator's round mode.

But, to round a real random number to the nearest float or to round it to the next smaller float, doesn't change the probabilities of the floats, except for those very few border floats. This is the difference of the perfect random float generator's round and truncate modes. In this regard, the model of having a high precision represetation of a real random number and then most accurately round it to the nearest float, is useless. The value of the float matters and that the value is given with a right probability. If the value is got by rounding or truncating, don't matter. It is simpler just draw a number from the complete uniform distribution of floats, i.e. use the perfect random float generator's truncate mode.

The distributions at 0.5 are, without rounding

P(f <= 0.5) = 0.5 + 2-53
P(f < 0.5) = 0.5
P(f = 0.5) = 2-53
with rounding

P(f <= 0.5) = 0.5 + 2-54
P(f < 0.5) = 0.5 - 2-55
P(f = 0.5) = 2-54 + 2-55 ~ 2-53.4
Implementing rounding in functions
The functions Float64_64 and Float64_1024 can be modified for rounding very simply. The modification for Float64_64 is below. The zeros is the number of leading zeros in urand.

    Replace
    f := float64((urand << zeros) >> 11) / (1<<53)  
    by 
    f := float64(((urand << zeros) >> 10 + 1) >> 1) / (1<<53) // Package prng
    or 
    f := float64((urand << zeros) | 1) / (1<<64)              // random_real.c                                   
The first rounding method takes a 54-bit unsigned integer value, adds 1 to it and then truncates it to a 53-bit value. This brings 1 to the distribution with the probability 2-54. Package prng functions Float64_64R and Float64_1024R use resampling, if the 1 happens. Rounding and preparing for resampling slow down these function less than 20%.

The two rounding methods are equivalent, although they do not look like it. For all unsigned integers urand > 0 they give the same f. The first method does the rounding explicitly and the random_real method, Campbell (2014), leaves it to the CPU. Setting the last bit to '1' by (u | 1) in random_real is essential. This prevents the IEEE 754 "ties to even" rule rounding downwards, if u ends with a '0' bit. Another essential point is, that the 64-bit value divided by 264 starts with a '1' bit and the f goes to [1/2, 1]. The explicit rounding and exact computations make the first method clearly faster.

Conclusions
The complete uniform distribution of floats, adjusted by rounding, is the most accurate floating-point approximation of the standard uniform distribution of real numbers. However, the difference to the non rounding, is so tiny that it's hard to see it is affecting anything, else but bringing the 1 into the distribution.

The cost of rounding is also small, but handling the 1 is nuisance, if it is not wanted. The first and bigger choice is between an evenly spaced distribution by fast divide methods and unevenly spaced distributions. The benefits of rounding should be some way justified by some use scenarios. Otherwise it is just simpler to use the unadjusted complete uniform distribution of floats. If the 1 is especially wanted into the distribution, the rounding is the way to do it.

Float64_64 is a small and fast function, a simple extension of the 53-bit divide method. At the cost of extra ~1.3 ns in execution time, it can return every float in 99.975% of the length of the unit interval and near zero it has 2048 x denser distribution than the 53-bit divide. Float64_64 is a good choice especially, if the accuracy of small numbers is an issue. Float64_64 has also ~equally fast rounding version, if the 1 is wanted in.

Claims and numbers in this article have still to be checked and tested.