'use strict';

// Disallow complex division written anywhere but `lib/cmplx.js` (ticket 0143).
//
// Fortran's `A / B` of COMPLEX*16 values is, under gfortran, Smith's method in
// a fixed operation order (`-fcx-fortran-rules`), and `A / D` with D real is
// the same with the divisor (D, +0). `cmplx.divTo( out, o, ar, ai, br, bi )`
// in lib/cmplx.js reproduces it bit for bit and allocates nothing; V8 inlines
// it, so it costs what an inline copy costs. Everything else is either wrong
// or a second copy of it:
//   - `( ar*br + ai*bi ) / ( br*br + bi*bi )` squares the divisor, so it
//     returns Infinity or NaN once |B| is below about 1e-154 or above about
//     1e154, where the reference returns the quotient (`sumsq`, `recip`);
//   - a local Smith copy (`if ( Math.abs( x ) <op> Math.abs( y ) ) { r = y / x;
//     d = x + y*r; ... / d; ... / d }`) drifts from the reference's operation
//     order and is one more place to fix (`smith`);
//   - `cmplx.div` and stdlib's `cdiv` allocate a Complex128 per call, about
//     a hundred times the cost (`alloc`).
// LAPACK's own ZLADIV/DLADIV are a different algorithm: their call sites use
// the zladiv/dladiv modules, which this rule exempts.

var EXEMPT = /(^|\/)lib\/(cmplx(\.test)?\.js$|lapack\/(dladiv|zladiv)\/)/;
var STDLIB_DIV = /(^@stdlib\/complex\/float64\/base\/div|^@stdlib\/math\/base\/ops\/cdiv)(\/|$)/;

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow complex division outside `cmplx.divTo` / `cmplx.divAt`'
		},
		'messages': {
			'sumsq': '`{{expr}}` divides by a sum of squares: a naive complex division, which returns Infinity or NaN once the divisor\'s modulus is below about 1e-154 or above about 1e154. Use `cmplx.divTo( out, o, ar, ai, br, bi )` (or `cmplx.divAt`) from lib/cmplx.js, which matches gfortran bit for bit and allocates nothing.',
			'recip': '`{{expr}}` multiplies by the reciprocal of a sum of squares: a naive complex division. Use `cmplx.divTo` / `cmplx.divAt` from lib/cmplx.js.',
			'smith': 'This is a local copy of Smith\'s complex division. Use `cmplx.divTo` / `cmplx.divAt` from lib/cmplx.js (the one copy, in gfortran\'s operation order); for the reference\'s ZLADIV/DLADIV use the zladiv/dladiv modules.',
			'alloc': '`{{expr}}` allocates a Complex128 per division. Use `cmplx.divTo` / `cmplx.divAt` from lib/cmplx.js into a module-level `new Float64Array( 2 )`.'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var filename = ( context.filename || context.getFilename() ).replace( /\\/g, '/' );
		var sourceCode = context.sourceCode || context.getSourceCode();
		var sumVars = {};
		var recipVars = {};
		var pending = [];

		if ( EXEMPT.test( filename ) ) {
			return {};
		}

		function text( node ) {
			return sourceCode.getText( node ).replace( /\s+/g, '' );
		}

		function unparen( node ) {
			return node;
		}

		function isSquare( node ) {
			node = unparen( node );
			return node.type === 'BinaryExpression' && node.operator === '*' && text( node.left ) === text( node.right );
		}

		function isSumOfSquares( node ) {
			node = unparen( node );
			return node.type === 'BinaryExpression' && node.operator === '+' && isSquare( node.left ) && isSquare( node.right );
		}

		function isSumDivisor( node ) {
			node = unparen( node );
			return isSumOfSquares( node ) || ( node.type === 'Identifier' && sumVars[ node.name ] === true );
		}

		function isAbs( node ) {
			return node.type === 'CallExpression' && text( node.callee ) === 'Math.abs' && node.arguments.length === 1;
		}

		// Walk a subtree (plain AST, no visitor keys needed for these node types).
		function walk( node, fn ) {
			var key;
			var v;
			var i;
			if ( !node || typeof node.type !== 'string' ) {
				return;
			}
			fn( node );
			for ( key in node ) {
				if ( key === 'parent' || key === 'loc' || key === 'range' ) {
					continue;
				}
				v = node[ key ];
				if ( Array.isArray( v ) ) {
					for ( i = 0; i < v.length; i++ ) {
						walk( v[ i ], fn );
					}
				} else if ( v && typeof v.type === 'string' ) {
					walk( v, fn );
				}
			}
		}

		// Smith: `if ( Math.abs( A ) <op> Math.abs( B ) )` whose consequent sets
		// `r = A / B` (or `B / A`), and divides by one denominator `d` at least
		// twice, where `d` is assigned a sum or difference involving `r`.
		function isSmith( node ) {
			var ratio = null;
			var dens = {};
			var counts = {};
			var a;
			var b;
			var k;
			if ( node.test.type !== 'BinaryExpression' || !/^[<>]=?$/.test( node.test.operator ) || !isAbs( node.test.left ) || !isAbs( node.test.right ) ) {
				return false;
			}
			a = text( node.test.left.arguments[ 0 ] );
			b = text( node.test.right.arguments[ 0 ] );
			walk( node.consequent, function visit( n ) {
				var id;
				var val;
				var t;
				if ( n.type === 'AssignmentExpression' && n.operator === '=' ) {
					id = n.left;
					val = n.right;
				} else if ( n.type === 'VariableDeclarator' && n.init ) {
					id = n.id;
					val = n.init;
				}
				if ( id && id.type === 'Identifier' ) {
					val = unparen( val );
					t = text( val ).replace( /^\((.*)\)$/, '$1' );
					if ( val.type === 'BinaryExpression' && val.operator === '/' && ( t === a + '/' + b || t === b + '/' + a ) ) {
						ratio = id.name;
					} else if ( ratio && val.type === 'BinaryExpression' && ( val.operator === '+' || val.operator === '-' ) && new RegExp( '\\b' + ratio + '\\b' ).test( text( val ) ) ) {
						dens[ id.name ] = true;
					}
				}
				if ( n.type === 'BinaryExpression' && n.operator === '/' && n.right.type === 'Identifier' ) {
					counts[ n.right.name ] = ( counts[ n.right.name ] || 0 ) + 1;
				}
			});
			if ( !ratio ) {
				return false;
			}
			for ( k in dens ) {
				if ( counts[ k ] >= 2 ) {
					return true;
				}
			}
			return false;
		}

		function record( id, val ) {
			if ( !id || id.type !== 'Identifier' || !val ) {
				return;
			}
			val = unparen( val );
			if ( isSumOfSquares( val ) ) {
				sumVars[ id.name ] = true;
			} else if ( val.type === 'BinaryExpression' && val.operator === '/' && isSumDivisor( val.right ) ) {
				recipVars[ id.name ] = true;
			}
		}

		return {
			'VariableDeclarator': function onDecl( node ) {
				record( node.id, node.init );
			},
			'AssignmentExpression': function onAssign( node ) {
				if ( node.operator === '=' ) {
					record( node.left, node.right );
				}
			},
			'BinaryExpression': function onBinary( node ) {
				pending.push( node );
			},
			'IfStatement': function onIf( node ) {
				if ( isSmith( node ) ) {
					context.report({
						'node': node.test,
						'messageId': 'smith'
					});
				}
			},
			'ImportDeclaration': function onImport( node ) {
				if ( STDLIB_DIV.test( node.source.value ) ) {
					context.report({
						'node': node,
						'messageId': 'alloc',
						'data': { 'expr': node.source.value }
					});
				}
			},
			'CallExpression': function onCall( node ) {
				var c = text( node.callee );
				if ( c === 'cmplx.div' ) {
					context.report({
						'node': node,
						'messageId': 'alloc',
						'data': { 'expr': 'cmplx.div(...)' }
					});
				}
			},
			// Assignments may follow their uses in source order (loops), so the
			// division checks run once the whole file has been seen.
			'Program:exit': function onExit() {
				var node;
				var i;
				for ( i = 0; i < pending.length; i++ ) {
					node = pending[ i ];
					// A ratio of two sums of squares (zlargv's `G2 / F2`, the
					// reference's own squared moduli) is real, not a division.
					if ( node.operator === '/' && isSumDivisor( node.right ) && !isSumDivisor( node.left ) ) {
						context.report({
							'node': node,
							'messageId': 'sumsq',
							'data': { 'expr': text( node ).slice( 0, 80 ) }
						});
					} else if ( node.operator === '*' && (
						( node.left.type === 'Identifier' && recipVars[ node.left.name ] ) ||
						( node.right.type === 'Identifier' && recipVars[ node.right.name ] )
					) ) {
						context.report({
							'node': node,
							'messageId': 'recip',
							'data': { 'expr': text( node ).slice( 0, 80 ) }
						});
					}
				}
			}
		};
	}
};

module.exports = rule;
