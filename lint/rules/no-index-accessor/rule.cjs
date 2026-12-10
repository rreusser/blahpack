'use strict';

// Disallow small functions that compute an array index from strides.
//
// A helper such as `function hij( r, c ) { return offsetH + ( r - 1 ) * strideH1
// + ( c - 1 ) * strideH2; }`, or a module-level `get2d( A, s1, s2, o, i, j )`,
// is a call at every element access. In hot loops V8 inlines only a limited
// budget of bytecode per function, so dozens of such calls crowd out other
// inlining (ticket 0164): converting twelve modules to direct indexing made
// dhseqr up to 5.4 times as fast, with bit-identical results. Index directly
// instead, with a 1-based base when the code counts from 1:
//
//     const bH = oH - sH1 - sH2;            // 1-based ( i, j )
//     H[ bH + ( i * sH1 ) + ( j * sH2 ) ]
//
// `bin/codemod-inline-accessors.mjs` performs the rewrite.
//
// The rule fires on a function whose body is at most three straight-line
// statements (returns, declarations, expressions; no loop or branch) and
// that computes, as a return value, an array subscript or a variable's
// initializer, a sum of an offset (a non-literal term) and a product of an
// expression in one of the function's parameters with a stride (a name that
// begins `s`, `stride`, `ld` or `inc`, case-insensitive, or a parameter).
// Helpers that read a value at an index the caller computed (`cabs1( v, idx )`,
// `v[ idx ] + v[ idx + 1 ]`) do not match: their subscripts have no product.

var STRIDE = /^(s|stride|ld|inc)/i;

function terms( node, out ) {
	if ( node.type === 'BinaryExpression' && ( node.operator === '+' || node.operator === '-' ) ) {
		terms( node.left, out );
		terms( node.right, out );
	} else {
		out.push( node );
	}
	return out;
}

function mentions( node, names ) {
	var k;
	var v;
	if ( !node || typeof node.type !== 'string' ) {
		return false;
	}
	if ( node.type === 'Identifier' ) {
		return names.has( node.name );
	}
	for ( k in node ) {
		if ( k === 'parent' || !Object.prototype.hasOwnProperty.call( node, k ) ) {
			continue;
		}
		v = node[ k ];
		if ( Array.isArray( v ) ) {
			if ( v.some( function some( x ) {
				return mentions( x, names );
			}) ) {
				return true;
			}
		} else if ( v && typeof v.type === 'string' && mentions( v, names ) ) {
			return true;
		}
	}
	return false;
}

function isStride( node, params ) {
	return node.type === 'Identifier' && ( STRIDE.test( node.name ) || params.has( node.name ) );
}

// A product `P * S` (either order) with P mentioning a parameter and S a stride.
function isIndexTerm( node, params ) {
	if ( node.type !== 'BinaryExpression' || node.operator !== '*' ) {
		return false;
	}
	if ( isStride( node.right, params ) && mentions( node.left, params ) && !( node.left.type === 'Identifier' && STRIDE.test( node.left.name ) && !params.has( node.left.name ) ) ) {
		return true;
	}
	if ( isStride( node.left, params ) && mentions( node.right, params ) ) {
		return true;
	}
	// Nested: `2 * ( ( ii + jj * lda ) * sa )`.
	return isIndexTerm( node.left, params ) || isIndexTerm( node.right, params );
}

function isIndexExpression( node, params ) {
	var t;
	if ( !node ) {
		return false;
	}
	t = terms( node, [] );
	if ( t.length < 2 ) {
		return false;
	}
	return t.some( function some( x ) {
		return isIndexTerm( x, params );
	}) && t.some( function some( x ) {
		return x.type === 'Identifier' || x.type === 'MemberExpression';
	});
}

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow small functions that compute an array index from strides'
		},
		'messages': {
			'accessor': '`{{name}}` computes an array index from strides at every call; inlined calls like it crowd out V8\'s inlining budget in hot loops (ticket 0164). Index directly, with a 1-based base such as `const bA = oA - sA1 - sA2;` and `A[ bA + ( i * sA1 ) + ( j * sA2 ) ]`; `bin/codemod-inline-accessors.mjs` performs the rewrite.'
		},
		'schema': [],
		'type': 'suggestion'
	},
	'create': function main( context ) {
		function check( fn ) {
			var params;
			var body;
			var hit;
			var name;
			if ( fn.body.type !== 'BlockStatement' ) {
				body = [ fn.body ];
			} else {
				body = fn.body.body;
				if ( body.length === 0 || body.length > 3 ) {
					return;
				}
				// Straight-line only: a helper, not a routine with loops or branches.
				if ( !body.every( function e( st ) {
					return st.type === 'ReturnStatement' || st.type === 'VariableDeclaration' || st.type === 'ExpressionStatement';
				}) ) {
					return;
				}
			}
			params = new Set( fn.params.filter( function f( p ) {
				return p.type === 'Identifier';
			}).map( function m( p ) {
				return p.name;
			}) );
			if ( params.size === 0 ) {
				return;
			}
			hit = false;
			function visit( node ) {
				var k;
				var v;
				if ( hit || !node || typeof node.type !== 'string' ) {
					return;
				}
				if ( node !== fn && /Function/.test( node.type ) ) {
					return;
				}
				if ( ( node.type === 'ReturnStatement' && isIndexExpression( node.argument, params ) ) ||
					( node.type === 'MemberExpression' && node.computed && isIndexExpression( node.property, params ) ) ||
					( node.type === 'VariableDeclarator' && isIndexExpression( node.init, params ) ) ||
					( node !== fn.body && fn.body.type !== 'BlockStatement' && node === fn.body && isIndexExpression( node, params ) ) ) {
					hit = true;
					return;
				}
				for ( k in node ) {
					if ( k === 'parent' || !Object.prototype.hasOwnProperty.call( node, k ) ) {
						continue;
					}
					v = node[ k ];
					if ( Array.isArray( v ) ) {
						v.forEach( visit );
					} else if ( v && typeof v.type === 'string' ) {
						visit( v );
					}
				}
			}
			body.forEach( visit );
			if ( fn.body.type !== 'BlockStatement' && isIndexExpression( fn.body, params ) ) {
				hit = true;
			}
			if ( hit ) {
				name = ( fn.id && fn.id.name ) || ( fn.parent && fn.parent.id && fn.parent.id.name ) || 'function';
				context.report({
					'node': fn.id || fn,
					'messageId': 'accessor',
					'data': { 'name': name }
				});
			}
		}
		return {
			'FunctionDeclaration': check,
			'FunctionExpression': check,
			'ArrowFunctionExpression': check
		};
	}
};

module.exports = rule;
