// target: lib/lapack/zgetrf2/lib/base.js
// expect: naive
function big( pivR, pivI, sfmin ) {
	return Math.sqrt( ( pivR * pivR ) + ( pivI * pivI ) ) >= sfmin;
}

export default big;
