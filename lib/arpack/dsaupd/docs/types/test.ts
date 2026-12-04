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

import dsaupd = require( './index' );


// TESTS //

// The function returns a number...
{
	dsaupd( {}, new Int32Array( 1 ), 'standard', 6, 'LM', 2, 0.0, new Float64Array( 6 ), 5, new Float64Array( 30 ), 6, new Int32Array( 11 ), new Int32Array( 11 ), new Float64Array( 18 ), new Float64Array( 65 ), 65, 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsaupd(); // $ExpectError
}

// The strided method returns a number...
{
	dsaupd.strided( {}, new Int32Array( 1 ), 'standard', 6, 'LM', 2, 0.0, new Float64Array( 6 ), 1, 0, 5, new Float64Array( 30 ), 1, 6, 0, new Int32Array( 11 ), 1, 0, new Int32Array( 11 ), 1, 0, new Float64Array( 18 ), 1, 0, new Float64Array( 65 ), 1, 0, 65, 1 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsaupd.strided(); // $ExpectError
}
