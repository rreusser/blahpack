/**
* Module loader hook for bin/minmax-sites.mjs: serves one module's `lib/base.js`
* (where its computation is; the other files are wrappers, the index and workspace
* sizing, whose MAX and MIN are integer) with every `Math.max(` and `Math.min(` call routed through a
* recorder, in memory, so the working tree is never touched.
*
* The recorder counts, per call site (`<file>:<line>:<column>`), how many calls
* had an argument that is not an integer (a fraction, an infinity or NaN). On
* exit each test process appends its counts, one JSON object per line, to the
* file named by MINMAX_OUT.
*
* Activated via NODE_OPTIONS="--import <this file>" with MINMAX_LIB (file URL
* of the module's `lib/` directory, with a trailing slash) and MINMAX_OUT.
*/

import { register } from 'node:module';

if ( process.env.MINMAX_LIB ) {
	register( new URL( import.meta.url ), {
		'data': {
			'lib': process.env.MINMAX_LIB
		}
	});
}

let lib = null;

const PRELUDE = 'const __minmaxRecord = globalThis.__minmaxRecord || ( globalThis.__minmaxRecord = ( () => { const counts = {}; process.on( \'exit\', () => { process.getBuiltinModule( \'node:fs\' ).appendFileSync( process.env.MINMAX_OUT, JSON.stringify( counts ) + \'\\n\' ); } ); return ( id, fn, ...args ) => { const c = counts[ id ] || ( counts[ id ] = [ 0, 0 ] ); c[ 0 ] += 1; for ( const a of args ) { if ( typeof a === \'number\' && !Number.isInteger( a ) ) { c[ 1 ] += 1; break; } } return fn( ...args ); }; } )() );\n';

export async function initialize( data ) {
	lib = data.lib;
}

/**
* Routes every `Math.max(` and `Math.min(` in `src` through the recorder. A
* match inside a comment or string is rewritten too, which is harmless there.
*
* @param {string} src - module source
* @param {string} file - path used in the site ids
* @returns {string} instrumented source, on the same lines as `src`
*/
function instrument( src, file ) {
	const lineStarts = [ 0 ];
	for ( let i = 0; i < src.length; i++ ) {
		if ( src[ i ] === '\n' ) {
			lineStarts.push( i + 1 );
		}
	}
	const position = ( offset ) => {
		let lo = 0;
		let hi = lineStarts.length - 1;
		while ( lo < hi ) {
			const mid = ( lo + hi + 1 ) >> 1;
			if ( lineStarts[ mid ] <= offset ) {
				lo = mid;
			} else {
				hi = mid - 1;
			}
		}
		return ( lo + 1 ) + ':' + ( offset - lineStarts[ lo ] + 1 );
	};
	const body = src.replace( /\bMath\.(max|min)\(/g, ( all, fn, offset ) => '__minmaxRecord( ' + JSON.stringify( file + ':' + position( offset ) ) + ', Math.' + fn + ', ' );
	// The prelude goes on the first line, so line numbers are unchanged.
	return PRELUDE.replace( /\n$/, ' ' ) + body;
}

export async function load( url, context, nextLoad ) {
	const res = await nextLoad( url, context );
	if ( lib && url === lib + 'base.js' ) {
		const src = String( res.source );
		if ( /\bMath\.(max|min)\(/.test( src ) ) {
			const file = decodeURIComponent( url.slice( lib.length ) );
			return { 'format': res.format || 'module', 'source': instrument( src, file ), 'shortCircuit': true };
		}
	}
	return res;
}

export { instrument };
