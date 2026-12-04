/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

import dsaitr = require( './index' );


// TESTS //

// The function returns a number...
{
	dsaitr( {}, new Int32Array( 1 ), 'standard', 4, 0, 2, 1, new Float64Array( 4 ), new Float64Array( 1 ), new Float64Array( 8 ), 4, new Float64Array( 4 ), 4, new Int32Array( 3 ), new Float64Array( 12 ) ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsaitr(); // $ExpectError
}

// The strided method returns a number...
{
	dsaitr.strided( {}, new Int32Array( 1 ), 'standard', 4, 0, 2, 1, new Float64Array( 4 ), 1, 0, new Float64Array( 1 ), new Float64Array( 8 ), 1, 4, 0, new Float64Array( 4 ), 1, 4, 0, new Int32Array( 3 ), 1, 0, new Float64Array( 12 ), 1, 0 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsaitr.strided(); // $ExpectError
}
