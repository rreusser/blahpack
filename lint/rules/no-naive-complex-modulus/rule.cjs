'use strict';

// Disallow computing the modulus of a complex number as `Math.sqrt( re*re + im*im )`.
//
// Fortran's `ABS( Z )` of a COMPLEX value is a scaled modulus (gfortran calls
// libm's `cabs`). The naive form squares first: it returns 0 when both parts
// are below about 1e-154 and Infinity when either is above about 1e154, where
// the reference returns the modulus. A routine that then divides by it
// produces Infinity or NaN, often with info = 0 (zlahqr made zgees return NaN
// for every input of norm below 1e-139; tickets 0026, 0142). Use
// `hypot( re, im )` from `lib/util.js`, which matches gfortran's ABS bit for bit
// (ticket 0150). LAPACK's DLAPY2 is a different formula: use the dlapy2 module.
//
// The rule fires only when the two squared operands are the real and imaginary
// parts of one complex value, recognized by their shape:
//   - `re` and `im` (any case), or two names that differ only in a trailing
//     `r`/`i` or `R`/`I` (`xr`/`xi`, `pivR`/`pivI`, `tempr`/`tempi`);
//   - `v[ k ]` and `v[ k + 1 ]` on the same array (an interleaved Float64 view).
// A real-valued `SQRT( A*A + B*B )` that the reference itself writes (dlaic1's
// `SQRT( S1*S1+S2*S2 )`, dorbdb1's norms `n1`/`n2`) is a faithful translation
// and does not match. Importing stdlib's `cabs` is rejected too: it is not
// libm's `cabs` and differs from the reference in the last bit.

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow `Math.sqrt( re*re + im*im )` as the modulus of a complex number'
		},
		'messages': {
			'stdlibCabs': '`@stdlib/math/base/special/cabs` differs from the reference\'s ABS (libm `cabs`) in the last bit for ordinary inputs, and needs a Complex128 per call. Use `hypot( re, im )` from lib/util.js, which matches it bit for bit (ticket 0150).',
			'mathHypot': '`Math.hypot( {{re}}, {{im}} )` differs from the reference\'s ABS (libm `cabs`) in the last bit for ordinary inputs (ticket 0146). Use `hypot( {{re}}, {{im}} )` from lib/util.js, which matches it bit for bit (ticket 0150).',
			'naive': '`Math.sqrt( {{re}}*{{re}} + {{im}}*{{im}} )` is the modulus of a complex number computed by squaring, which underflows to 0 below about 1e-154 and overflows above about 1e154 where Fortran\'s ABS (a scaled `cabs`) does not. Use `hypot( {{re}}, {{im}} )` from lib/util.js, which matches the reference\'s ABS bit for bit.'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var sourceCode = context.sourceCode || context.getSourceCode();

		function strip( node ) {
			return node;
		}

		// The operand X of a product X*X, or null.
		function squared( node ) {
			var a;
			var b;
			node = strip( node );
			if ( node.type !== 'BinaryExpression' || node.operator !== '*' ) {
				return null;
			}
			a = sourceCode.getText( node.left ).replace( /\s+/g, '' );
			b = sourceCode.getText( node.right ).replace( /\s+/g, '' );
			return ( a === b ) ? node.left : null;
		}

		function text( node ) {
			return sourceCode.getText( node ).replace( /\s+/g, '' );
		}

		// Whether `node` is `v[ k + 1 ]` for `base` = `v[ k ]`.
		function isNextElement( base, node ) {
			var p;
			if ( base.type !== 'MemberExpression' || node.type !== 'MemberExpression' || !base.computed || !node.computed ) {
				return false;
			}
			if ( text( base.object ) !== text( node.object ) ) {
				return false;
			}
			p = node.property;
			if ( base.property.type === 'Literal' && p.type === 'Literal' && typeof base.property.value === 'number' ) {
				return p.value === base.property.value + 1;
			}
			return p.type === 'BinaryExpression' && p.operator === '+' && p.right.type === 'Literal' && p.right.value === 1 && text( p.left ) === text( base.property );
		}

		function isComplexPair( x, y ) {
			var a;
			var b;
			if ( isNextElement( x, y ) ) {
				return true;
			}
			if ( x.type !== 'Identifier' || y.type !== 'Identifier' ) {
				return false;
			}
			a = x.name;
			b = y.name;
			if ( /^re$/i.test( a ) && /^im$/i.test( b ) ) {
				return true;
			}
			if ( a.length !== b.length || a.length < 2 ) {
				return false;
			}
			return a.slice( 0, -1 ) === b.slice( 0, -1 ) && (
				( a.slice( -1 ) === 'r' && b.slice( -1 ) === 'i' ) ||
				( a.slice( -1 ) === 'R' && b.slice( -1 ) === 'I' )
			);
		}

		return {
			'ImportDeclaration': function onImport( node ) {
				if ( /^@stdlib\/math\/base\/special\/cabs(\/|$)/.test( node.source.value ) ) {
					context.report({
						'node': node,
						'messageId': 'stdlibCabs'
					});
				}
			},
			'CallExpression': function onCall( node ) {
				var arg;
				var x;
				var y;
				var c = node.callee;
				if ( c.type === 'MemberExpression' && !c.computed && c.object.type === 'Identifier' && c.object.name === 'Math' && c.property.name === 'hypot' && node.arguments.length === 2 ) {
					context.report({
						'node': node,
						'messageId': 'mathHypot',
						'data': { 're': text( node.arguments[ 0 ] ), 'im': text( node.arguments[ 1 ] ) }
					});
					return;
				}
				if ( c.type !== 'MemberExpression' || c.computed || c.object.type !== 'Identifier' || c.object.name !== 'Math' || c.property.name !== 'sqrt' || node.arguments.length !== 1 ) {
					return;
				}
				arg = node.arguments[ 0 ];
				if ( arg.type !== 'BinaryExpression' || arg.operator !== '+' ) {
					return;
				}
				x = squared( arg.left );
				y = squared( arg.right );
				if ( !x || !y ) {
					return;
				}
				if ( isComplexPair( x, y ) || isComplexPair( y, x ) ) {
					context.report({
						'node': node,
						'messageId': 'naive',
						'data': { 're': text( x ), 'im': text( y ) }
					});
				}
			}
		};
	}
};

module.exports = rule;
