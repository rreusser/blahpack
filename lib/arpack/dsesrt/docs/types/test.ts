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

import dsesrt from './index';


// TESTS //

// The function returns void...
{
	dsesrt( 'LA', true, 2, new Float64Array( 4 ), 1, 2, new Float64Array( 4 ), 2 ); // $ExpectType void
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsesrt(); // $ExpectError
}

// The strided method returns void...
{
	dsesrt.strided( 'LA', true, 2, new Float64Array( 4 ), 1, 0, 2, new Float64Array( 4 ), 1, 2, 0 ); // $ExpectType void
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsesrt.strided(); // $ExpectError
}
