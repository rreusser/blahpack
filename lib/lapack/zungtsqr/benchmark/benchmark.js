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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import zlatsqr from './../../zlatsqr/lib/base.js';
import pkgJson from './../package.json' with { type: 'json' };
import zungtsqr from './../lib/zungtsqr.js';


// VARIABLES //

const pkg = pkgJson.name;



// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} M - number of matrix rows
* @returns {Function} benchmark function
*/
function createBenchmark( M ) {
	/** @type {Complex128Array} */
	let WORK;
	/** @type {number} */
	let mb;
	let numblk;

	const N = 4;
	const nb = 2;
	mb = ( M < 32 ) ? M : 32;
	if ( mb <= N ) {
		mb = N + 1;
	}
	numblk = Math.ceil( ( M - N ) / ( mb - N ) );
	if ( numblk < 1 ) {
		numblk = 1;
	}
	const Awrk = new Complex128Array( M * N );
	const T = new Complex128Array( nb * numblk * N );
	WORK = new Complex128Array( nb * N );

	// Pre-factor with zlatsqr so the benchmark sees a valid V/T pair.
	zlatsqr( M, N, mb, nb, Awrk, 1, M, 0, T, 1, nb, 0, WORK, 1, 0 );
	WORK = new Complex128Array( ( M + nb ) * N );

	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			y = zungtsqr( 'column-major', M, N, mb, nb, Awrk, M, T, nb, WORK );
			if ( Number.isNaN( y ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( y ) ) {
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
		bench( format( '%s:M=%d', pkg, len ), f );
	}
}

main();
