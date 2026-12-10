/**
* The stdlib modules that are a JavaScript builtin, and the tokens the
* mutant gates hash with that rename undone (ticket 0138).
*
* bin/codemod-builtin-math.mjs replaces each module below with its builtin
* (`abs( x )` -> `Math.abs( x )`). The break- and value-mutant gates key their
* equivalence proofs on a hash of the code's tokens, so that rename used to
* make every proof in a touched file stale although no behaviour changed.
* `canonicalTokens` spells an identifier bound to one of these imports as the
* builtin the codemod writes, so a file hashes the same before and after the
* codemod; any other change to the tokens still changes the key.
*/

import * as espree from 'espree';

/**
* Module (without `/lib/index.js`) -> the builtin the codemod writes for it.
*/
export const BUILTIN = {
	'@stdlib/math/base/special/abs': 'Math.abs',
	'@stdlib/math/base/special/sqrt': 'Math.sqrt',
	'@stdlib/math/base/special/floor': 'Math.floor',
	'@stdlib/math/base/special/trunc': 'Math.trunc',
	'@stdlib/math/base/special/max': 'Math.max',
	'@stdlib/math/base/special/min': 'Math.min',
	'@stdlib/math/base/special/fast/max': 'Math.max',
	'@stdlib/math/base/special/fast/min': 'Math.min',
	'@stdlib/number/float64/base/to-float32': 'Math.fround',
	'@stdlib/math/base/assert/is-nan': 'Number.isNaN',
	'@stdlib/constants/float64/eps': 'Number.EPSILON',
	'@stdlib/constants/float64/max': 'Number.MAX_VALUE'
};

/**
* Strips a trailing `/lib/index.js` from an import specifier.
*
* @param {string} spec - import specifier
* @returns {string} module
*/
export function moduleOf( spec ) {
	return spec.replace( /\/lib\/index\.js$/, '' );
}

/**
* Reads a module's default imports of the modules in `BUILTIN`.
*
* @param {string} src - module source
* @returns {Map<string, string>} local name -> builtin (`'Math.abs'`)
*/
export function importRenames( src ) {
	const out = new Map();
	const re = /^\s*import\s+([A-Za-z_$][\w$]*)\s+from\s+['"]([^'"]+)['"]/gm;
	let m;
	while ( ( m = re.exec( src ) ) !== null ) {
		const builtin = BUILTIN[ moduleOf( m[ 2 ] ) ];
		if ( builtin ) {
			out.set( m[ 1 ], builtin );
		}
	}
	return out;
}

/**
* Tokenizes a code fragment and joins the token values with spaces, writing an identifier bound to a `BUILTIN` import as the builtin's tokens.
*
* A token that follows `.` is a property name, not the binding, and keeps its spelling. With no renames the result is the plain token string the gates always hashed, so keys of code without such imports do not change.
*
* @param {string} text - code fragment
* @param {Map<string, string>} [renames] - from `importRenames`
* @returns {string} tokens
*/
export function canonicalTokens( text, renames ) {
	const tokens = espree.tokenize( text, { 'ecmaVersion': 2022, 'sourceType': 'module' } );
	const out = [];
	for ( let i = 0; i < tokens.length; i++ ) {
		const t = tokens[ i ];
		const prev = tokens[ i - 1 ];
		if ( renames && renames.size && t.type === 'Identifier' && renames.has( t.value ) && !( prev && prev.type === 'Punctuator' && ( prev.value === '.' || prev.value === '?.' ) ) ) {
			out.push( renames.get( t.value ).split( '.' ).join( ' . ' ) );
		} else {
			out.push( t.value );
		}
	}
	return out.join( ' ' );
}
