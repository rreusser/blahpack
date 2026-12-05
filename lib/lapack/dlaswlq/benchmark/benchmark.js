/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlaswlq from './../lib/dlaswlq.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function for a given problem size.
*
* @private
* @param {PositiveInteger} N - number of columns
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	/** @type {number} */
	let M;
	M = 8;
	const mb = 4;
	const nb = 32;
	if ( N < M ) {
		M = N;
	}
	const nblk = ( nb > M && nb < N ) ? Math.ceil( ( N - M ) / ( nb - M ) ) : 1;
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let info, i, j;

		const Aorig = uniform( M * N, -1.0, 1.0, options );
		const A = new Float64Array( Aorig.length );
		const T = new Float64Array( mb * M * nblk );
		const WORK = new Float64Array( mb * M );

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			// Reset A so each iteration sees fresh input.
			for ( j = 0; j < A.length; j++ ) {
				A[ j ] = Aorig[ j ];
			}
			info = dlaswlq( 'column-major', M, N, mb, nb, A, M, T, mb, WORK );
			if ( Number.isNaN( info ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( info ) ) {
			b.fail( 'should not return NaN' );
		}
		b.pass( 'benchmark finished' );
		b.end();
	}
}


// MAIN //

/**
* Main execution sequence.
*
* @private
*/
function main() {
	let len, f, i;

	const min = 1; // 10^min
	const max = 3; // 10^max

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:len=%d', pkg, len ), f );
	}
}

main();
