/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    Tests of the DIVA integrator (MATH77) on the Kepler problem.
 *
 *    References
 *      Krogh, F. T. MATH77 Chapter 14.1, Variable Order Adams Method for Ordinary Differential Equations,
 *          July 11, 2015.
 *      Montenbruck, O., Gill, E. (2000). Satellite Orbits. Springer. Sections 2.1 and 2.2 (two-body equation,
 *          Kepler's equation M = E - e sin E, position and velocity from E).
 *
 *    Units: length a, time 1/n, mu = 1. a = 1, e = 0.1, periapsis at t = 0. Initial state (0.9, 0, 0, v0) with
 *    v0 = sqrt( mu (1 + e) / (a (1 - e)) ). t_end = 20 pi in double (10 revolutions).
 *
 *    Test A: the wrapper gives the same bits as a direct call of the C functions of DIVA.
 *    Test B: the error against the exact Kepler solution decreases with the tolerance.
 *    Test C: integrateTo gives the end time to the last bit, forward and backward.
 *
 *    Tests T1 to T6: one absolute tolerance for the position values and one for the velocity values (Option 16 with
 *    NEQ / 3 groups). Problem K6: the Kepler orbit above, turned about the x axis by i with cos i = 0.8, sin i = 0.6;
 *    initial state (0.9, 0, 0, 0, 0.8 v0, 0.6 v0). T1: equal tolerances give the bits of one tolerance. T2: the
 *    wrapper against a direct driver with two groups. T3: the error matrix for 4 x 4 pairs of tolerances. T4: each
 *    tolerance goes to its equations. T5: bad input, clone( ) and a matrix state. T6: two bodies.
 */

#define BOOST_TEST_MAIN

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include <boost/test/included/unit_test.hpp>

#include "tudat/math/integrators/createNumericalIntegrator.h"
#include "tudat/math/integrators/divaIntegrator.h"

// Prototypes of the C functions of DIVA (third_parties/diva/diva.h and mess.h; CHAR_INT is char*, int).
extern "C" {
void diva( double[],
           double[],
           double[],
           long[],
           long,
           void ( * )( double[], double[], double[], long[] ),
           void ( * )( double[], double[], double[], long[] ),
           long,
           long,
           long,
           long,
           long[] );
void divaa( double[],
            double[],
            double[],
            long[],
            void ( * )( double[], double[], double[], long[] ),
            void ( * )( double[], double[], double[], long[] ) );
void divaco( long[], double[] );
void mess( long[], char*, int, long[] );
}

namespace tudat
{
namespace unit_tests
{

namespace
{

using numerical_integrators::DivaIntegrator;
using numerical_integrators::DivaSettings;

const double eccentricity = 0.1;
const double initialStep = 0.01;
const double tolerances[ 3 ] = { 1.0E-8, 1.0E-10, 1.0E-12 };

//! t_end = 20 pi in double: 62.83185307179586 (hex 0x1.f6a7a2955385ep+5).
double endTime( )
{
    const std::uint64_t bits = 0x404F6A7A2955385EULL;
    double value;
    std::memcpy( &value, &bits, sizeof( value ) );
    return value;
}

std::uint64_t bitsOf( const double value )
{
    std::uint64_t bits;
    std::memcpy( &bits, &value, sizeof( bits ) );
    return bits;
}

std::string text17( const double value )
{
    std::ostringstream stream;
    stream << std::setprecision( 17 ) << value;
    return stream.str( );
}

Eigen::VectorXd initialState( )
{
    Eigen::VectorXd state( 4 );
    state << 1.0 - eccentricity, 0.0, 0.0, std::sqrt( ( 1.0 + eccentricity ) / ( 1.0 * ( 1.0 - eccentricity ) ) );
    return state;
}

//! Kepler derivative (two-body equation with mu = 1) on raw arrays; the same operations everywhere.
void keplerDerivative( const double* y, double* f )
{
    const double r2 = y[ 0 ] * y[ 0 ] + y[ 1 ] * y[ 1 ];
    const double r = std::sqrt( r2 );
    const double r3 = r * r2;
    f[ 0 ] = y[ 2 ];
    f[ 1 ] = y[ 3 ];
    f[ 2 ] = -y[ 0 ] / r3;
    f[ 3 ] = -y[ 1 ] / r3;
}

long derivativeCounter = 0;

Eigen::VectorXd keplerStateDerivative( const double, const Eigen::VectorXd& state )
{
    derivativeCounter++;
    Eigen::VectorXd derivative( 4 );
    keplerDerivative( state.data( ), derivative.data( ) );
    return derivative;
}

//! Exact Kepler state at t (a = 1, n = 1, periapsis at t = 0): Kepler's equation by Newton.
Eigen::Vector4d exactState( const double t )
{
    const double meanAnomaly = t;
    double eccentricAnomaly = meanAnomaly;
    int iterations = 0;
    while( true )
    {
        const double correction = ( eccentricAnomaly - eccentricity * std::sin( eccentricAnomaly ) - meanAnomaly ) /
                ( 1.0 - eccentricity * std::cos( eccentricAnomaly ) );
        eccentricAnomaly -= correction;
        if( std::fabs( correction ) <= 4.0E-16 * std::max( 1.0, std::fabs( eccentricAnomaly ) ) )
        {
            break;
        }
        if( ++iterations > 50 )
        {
            throw std::runtime_error( "Kepler equation: no convergence in 50 iterations at t = " + text17( t ) );
        }
    }
    const double sqrtOneMinusE2 = std::sqrt( 1.0 - eccentricity * eccentricity );
    const double denominator = 1.0 - eccentricity * std::cos( eccentricAnomaly );
    Eigen::Vector4d state;
    state << std::cos( eccentricAnomaly ) - eccentricity, sqrtOneMinusE2 * std::sin( eccentricAnomaly ),
            -std::sin( eccentricAnomaly ) / denominator, sqrtOneMinusE2 * std::cos( eccentricAnomaly ) / denominator;
    return state;
}

double energy( const Eigen::VectorXd& state )
{
    return 0.5 * ( state( 2 ) * state( 2 ) + state( 3 ) * state( 3 ) ) - 1.0 / std::sqrt( state( 0 ) * state( 0 ) + state( 1 ) * state( 1 ) );
}

//! One recorded step: t and the 4 state values.
struct StepRecord {
    double t;
    double y[ 4 ];
};

bool sameBits( const StepRecord& a, const StepRecord& b )
{
    return std::memcmp( &a, &b, sizeof( StepRecord ) ) == 0;
}

//! Result of a run of the direct driver or of the wrapper.
struct RunRecord {
    std::vector< StepRecord > steps;
    std::vector< double > stepSizes;
    StepRecord finalPoint;
    long derivativeCalls = 0;
    long numberOfSteps = 0;
};

// State of the direct driver (DIVAF and DIVAO have no user-data argument).
RunRecord* driverRecord = nullptr;
long driverLastKstep = 0;
bool driverStopAtEnd = false;

extern "C" void driverDivaf( double[], double y[], double f[], long[] )
{
    driverRecord->derivativeCalls++;
    keplerDerivative( y, f );
}

extern "C" void driverDivao( double tspecs[], double y[], double[], long kord[] )
{
    if( kord[ 0 ] != 6 )
    {
        return;
    }
    long id[ 5 ];
    double rd[ 3 ];
    ::divaco( id, rd );
    if( id[ 1 ] <= driverLastKstep )
    {
        return;
    }
    driverLastKstep = id[ 1 ];
    StepRecord record;
    record.t = tspecs[ 0 ];
    std::memcpy( record.y, y, sizeof( record.y ) );
    driverRecord->steps.push_back( record );
    driverRecord->stepSizes.push_back( tspecs[ 1 ] );
    if( driverStopAtEnd && tspecs[ 0 ] >= endTime( ) )
    {
        kord[ 0 ] = -1;
    }
}

//! Direct driver of the C DIVA (mode 1: A1, integrate to t_end; mode 2: A2, steps until t >= t_end).
RunRecord runDriver( const int mode, const double tolerance )
{
    const long neq = 4;
    RunRecord record;
    std::vector< double > tspecs = { 0.0, initialStep, 1.0E+150, ( mode == 1 ) ? endTime( ) : 1.0E+150 };
    std::vector< double > y( 2 * neq, 0.0 );
    std::vector< double > f( 21 * neq + 1, 0.0 );
    std::vector< long > kord( neq + 4, 0 );
    std::vector< long > iopt = { -2, 1, 3, 1, 6, -1, 16, neq + 4, neq + 1, 0 };
    const Eigen::VectorXd x0 = initialState( );
    for( int i = 0; i < 4; i++ )
    {
        y[ i ] = x0( i );
    }
    kord[ 0 ] = 0;
    kord[ neq + 3 ] = neq;
    f[ neq ] = tolerance;
    long messActions[ 3 ] = { 20, 8, 51 };
    long messData[ 1 ] = { 0 };
    char messText[ 2 ] = " ";
    ::mess( messActions, messText, 1, messData );

    driverRecord = &record;
    driverLastKstep = 0;
    driverStopAtEnd = ( mode == 2 );
    ::diva( tspecs.data( ), y.data( ), f.data( ), kord.data( ), neq, driverDivaf, driverDivao, 4, 2 * neq, 21 * neq + 1, neq + 4,
            iopt.data( ) );
    int calls = 1;
    while( !( mode == 1 && kord[ 0 ] == 1 ) && !( mode == 2 && kord[ 0 ] < 0 ) )
    {
        if( kord[ 0 ] != 3 || calls >= 100 )
        {
            throw std::runtime_error( "Direct DIVA driver: unexpected return with KORD(1) = " + std::to_string( kord[ 0 ] ) );
        }
        ::divaa( tspecs.data( ), y.data( ), f.data( ), kord.data( ), driverDivaf, driverDivao );
        calls++;
    }
    driverRecord = nullptr;
    record.finalPoint.t = tspecs[ 0 ];
    std::memcpy( record.finalPoint.y, y.data( ), sizeof( record.finalPoint.y ) );
    record.numberOfSteps = static_cast< long >( record.steps.size( ) );
    return record;
}

StepRecord makeRecord( const double t, const Eigen::VectorXd& state )
{
    StepRecord record;
    record.t = t;
    for( int i = 0; i < 4; i++ )
    {
        record.y[ i ] = state( i );
    }
    return record;
}

//! Wrapper in the integrateTo mode (A1).
RunRecord runWrapperA1( const double tolerance )
{
    RunRecord record;
    derivativeCounter = 0;
    DivaIntegrator<> integrator( &keplerStateDerivative, 0.0, initialState( ), initialStep, tolerance );
    const Eigen::VectorXd finalState = integrator.integrateTo( endTime( ), initialStep );
    record.finalPoint = makeRecord( integrator.getCurrentIndependentVariable( ), finalState );
    record.derivativeCalls = derivativeCounter;
    BOOST_CHECK_EQUAL( integrator.getNumberOfDerivativeCalls( ), derivativeCounter );
    record.numberOfSteps = integrator.getNumberOfSteps( );
    return record;
}

//! Wrapper in the stepping mode (A2).
RunRecord runWrapperA2( const double tolerance )
{
    RunRecord record;
    derivativeCounter = 0;
    DivaIntegrator<> integrator( &keplerStateDerivative, 0.0, initialState( ), initialStep, tolerance );
    double stepSize = initialStep;
    do
    {
        const Eigen::VectorXd state = integrator.performIntegrationStep( stepSize );
        record.steps.push_back( makeRecord( integrator.getCurrentIndependentVariable( ), state ) );
        stepSize = integrator.getNextStepSize( );
        record.stepSizes.push_back( stepSize );
    } while( integrator.getCurrentIndependentVariable( ) < endTime( ) );
    record.finalPoint = record.steps.back( );
    record.derivativeCalls = derivativeCounter;
    BOOST_CHECK_EQUAL( integrator.getNumberOfDerivativeCalls( ), derivativeCounter );
    record.numberOfSteps = integrator.getNumberOfSteps( );
    return record;
}

std::string describe( const StepRecord& record )
{
    return "t = " + text17( record.t ) + ", state = (" + text17( record.y[ 0 ] ) + ", " + text17( record.y[ 1 ] ) + ", " +
            text17( record.y[ 2 ] ) + ", " + text17( record.y[ 3 ] ) + ")";
}

//! Compare two runs by bits; report the first step that differs.
void checkSameRun( const RunRecord& a, const RunRecord& b, const bool compareSteps, const std::string& name )
{
    BOOST_CHECK_EQUAL( a.derivativeCalls, b.derivativeCalls );
    BOOST_CHECK_EQUAL( a.numberOfSteps, b.numberOfSteps );
    BOOST_CHECK_MESSAGE( sameBits( a.finalPoint, b.finalPoint ),
                         name + ": final point differs: " + describe( a.finalPoint ) + " against " + describe( b.finalPoint ) );
    if( compareSteps )
    {
        BOOST_CHECK_EQUAL( a.steps.size( ), b.steps.size( ) );
        for( std::size_t k = 0; k < std::min( a.steps.size( ), b.steps.size( ) ); k++ )
        {
            if( !sameBits( a.steps[ k ], b.steps[ k ] ) )
            {
                BOOST_ERROR( name + ": first different step " + std::to_string( k + 1 ) + ": " + describe( a.steps[ k ] ) + " against " +
                             describe( b.steps[ k ] ) );
                break;
            }
        }
    }
}

//! Sends std::cerr to a string buffer; the destructor (or restore) puts back the old buffer, also after an exception.
class CerrCapture
{
public:
    CerrCapture( ): oldBuffer_( std::cerr.rdbuf( buffer_.rdbuf( ) ) ) {}

    ~CerrCapture( )
    {
        restore( );
    }

    CerrCapture( const CerrCapture& ) = delete;
    CerrCapture& operator=( const CerrCapture& ) = delete;

    void restore( )
    {
        if( oldBuffer_ != nullptr )
        {
            std::cerr.rdbuf( oldBuffer_ );
            oldBuffer_ = nullptr;
        }
    }

    std::string str( ) const
    {
        return buffer_.str( );
    }

private:
    std::stringstream buffer_;
    std::streambuf* oldBuffer_;
};

}  // namespace

namespace
{

// Helpers of the tests T1 to T6: separate position and velocity tolerances (Option 16 with NEQ / 3 groups).

using numerical_integrators::NumericalIntegrator;

//! Problem K6: the Kepler orbit of the tests above, turned about the x axis by i with cos i = 0.8, sin i = 0.6.
Eigen::VectorXd initialState6( )
{
    const Eigen::VectorXd state4 = initialState( );
    Eigen::VectorXd state( 6 );
    state << state4( 0 ), 0.0, 0.0, 0.0, 0.8 * state4( 3 ), 0.6 * state4( 3 );
    return state;
}

//! Kepler derivative in 3 dimensions (mu = 1) on raw arrays; the same operations everywhere.
void keplerDerivative6( const double* y, double* f )
{
    const double r2 = y[ 0 ] * y[ 0 ] + y[ 1 ] * y[ 1 ] + y[ 2 ] * y[ 2 ];
    const double r = std::sqrt( r2 );
    const double r3 = r * r2;
    f[ 0 ] = y[ 3 ];
    f[ 1 ] = y[ 4 ];
    f[ 2 ] = y[ 5 ];
    f[ 3 ] = -y[ 0 ] / r3;
    f[ 4 ] = -y[ 1 ] / r3;
    f[ 5 ] = -y[ 2 ] / r3;
}

Eigen::VectorXd keplerStateDerivative6( const double, const Eigen::VectorXd& state )
{
    derivativeCounter++;
    Eigen::VectorXd derivative( 6 );
    keplerDerivative6( state.data( ), derivative.data( ) );
    return derivative;
}

//! Two bodies: the K6 derivative for each half of a state of 12 values.
Eigen::VectorXd keplerStateDerivative12( const double, const Eigen::VectorXd& state )
{
    derivativeCounter++;
    Eigen::VectorXd derivative( 12 );
    keplerDerivative6( state.data( ), derivative.data( ) );
    keplerDerivative6( state.data( ) + 6, derivative.data( ) + 6 );
    return derivative;
}

//! The K6 derivative for each column of a 6 x M matrix.
Eigen::MatrixXd keplerMatrixDerivative( const double, const Eigen::MatrixXd& state )
{
    Eigen::MatrixXd derivative( state.rows( ), state.cols( ) );
    for( Eigen::Index column = 0; column < state.cols( ); column++ )
    {
        keplerDerivative6( state.col( column ).data( ), derivative.col( column ).data( ) );
    }
    return derivative;
}

//! Exact K6 state: ( x, 0.8 y, 0.6 y, vx, 0.8 vy, 0.6 vy ) from the exact plane state ( x, y, vx, vy ).
Eigen::VectorXd exactState6( const double t )
{
    const Eigen::Vector4d plane = exactState( t );
    Eigen::VectorXd state( 6 );
    state << plane( 0 ), 0.8 * plane( 1 ), 0.6 * plane( 1 ), plane( 2 ), 0.8 * plane( 3 ), 0.6 * plane( 3 );
    return state;
}

double energy6( const Eigen::VectorXd& state )
{
    return 0.5 * state.segment( 3, 3 ).squaredNorm( ) - 1.0 / state.segment( 0, 3 ).norm( );
}

//! One recorded step: t and 6 state values.
struct StepRecord6 {
    double t;
    double y[ 6 ];
};

bool sameBits6( const StepRecord6& a, const StepRecord6& b )
{
    return std::memcmp( &a, &b, sizeof( StepRecord6 ) ) == 0;
}

//! Result of a run with 6 state values.
struct RunRecord6 {
    std::vector< StepRecord6 > steps;
    StepRecord6 finalPoint;
    long derivativeCalls = 0;
    long numberOfSteps = 0;
};

StepRecord6 makeRecord6( const double t, const double* values )
{
    StepRecord6 record;
    record.t = t;
    std::memcpy( record.y, values, sizeof( record.y ) );
    return record;
}

std::string describe6( const StepRecord6& record )
{
    std::string text = "t = " + text17( record.t ) + ", state = (";
    for( int i = 0; i < 6; i++ )
    {
        text += text17( record.y[ i ] ) + ( ( i < 5 ) ? ", " : ")" );
    }
    return text;
}

//! Compare two runs with 6 values by bits; report the first step that differs.
void checkSameRun6( const RunRecord6& a, const RunRecord6& b, const bool compareSteps, const std::string& name )
{
    BOOST_CHECK_MESSAGE( a.derivativeCalls == b.derivativeCalls,
                         name + ": derivative calls " + std::to_string( a.derivativeCalls ) + " against " + std::to_string( b.derivativeCalls ) );
    BOOST_CHECK_MESSAGE( a.numberOfSteps == b.numberOfSteps,
                         name + ": steps " + std::to_string( a.numberOfSteps ) + " against " + std::to_string( b.numberOfSteps ) );
    BOOST_CHECK_MESSAGE( sameBits6( a.finalPoint, b.finalPoint ),
                         name + ": final point differs: " + describe6( a.finalPoint ) + " against " + describe6( b.finalPoint ) );
    if( compareSteps )
    {
        BOOST_CHECK_EQUAL( a.steps.size( ), b.steps.size( ) );
        for( std::size_t k = 0; k < std::min( a.steps.size( ), b.steps.size( ) ); k++ )
        {
            if( !sameBits6( a.steps[ k ], b.steps[ k ] ) )
            {
                BOOST_ERROR( name + ": first different step " + std::to_string( k + 1 ) + ": " + describe6( a.steps[ k ] ) + " against " +
                             describe6( b.steps[ k ] ) );
                break;
            }
        }
    }
}

// State of the direct driver with 6 values.
RunRecord6* driver6Record = nullptr;
long driver6LastKstep = 0;
bool driver6StopAtEnd = false;

extern "C" void driver6Divaf( double[], double y[], double f[], long[] )
{
    driver6Record->derivativeCalls++;
    keplerDerivative6( y, f );
}

extern "C" void driver6Divao( double tspecs[], double y[], double[], long kord[] )
{
    if( kord[ 0 ] != 6 )
    {
        return;
    }
    long id[ 5 ];
    double rd[ 3 ];
    ::divaco( id, rd );
    if( id[ 1 ] <= driver6LastKstep )
    {
        return;
    }
    driver6LastKstep = id[ 1 ];
    driver6Record->steps.push_back( makeRecord6( tspecs[ 0 ], y ) );
    if( driver6StopAtEnd && tspecs[ 0 ] >= endTime( ) )
    {
        kord[ 0 ] = -1;
    }
}

//! Direct driver of the C DIVA on K6 with two tolerance groups (mode 1: A1, integrate to t_end; mode 2: A2, steps
//! until t >= t_end). Layout of Option 16: KORD(10) = 3, KORD(11) = 6, F(7) = position tolerance, F(8) = velocity
//! tolerance; F has 21 x 6 + 2 = 128 values (20 differences), KORD has 6 + 3 + 2 = 11 values.
RunRecord6 runDriver6( const int mode, const double positionTolerance, const double velocityTolerance )
{
    const long neq = 6;
    RunRecord6 record;
    std::vector< double > tspecs = { 0.0, initialStep, 1.0E+150, ( mode == 1 ) ? endTime( ) : 1.0E+150 };
    std::vector< double > y( 12, 0.0 );
    std::vector< double > f( 128, 0.0 );
    std::vector< long > kord( 11, 0 );
    std::vector< long > iopt = { -2, 1, 3, 1, 6, -1, 16, neq + 4, neq + 1, 0 };
    const Eigen::VectorXd x0 = initialState6( );
    for( int i = 0; i < 6; i++ )
    {
        y[ i ] = x0( i );
    }
    kord[ 0 ] = 0;
    kord[ 9 ] = 3;
    kord[ 10 ] = 6;
    f[ 6 ] = positionTolerance;
    f[ 7 ] = velocityTolerance;
    long messActions[ 3 ] = { 20, 8, 51 };
    long messData[ 1 ] = { 0 };
    char messText[ 2 ] = " ";
    ::mess( messActions, messText, 1, messData );

    driver6Record = &record;
    driver6LastKstep = 0;
    driver6StopAtEnd = ( mode == 2 );
    ::diva( tspecs.data( ), y.data( ), f.data( ), kord.data( ), neq, driver6Divaf, driver6Divao, 4, 12, 128, 11, iopt.data( ) );
    int calls = 1;
    while( !( mode == 1 && kord[ 0 ] == 1 ) && !( mode == 2 && kord[ 0 ] < 0 ) )
    {
        if( kord[ 0 ] != 3 || calls >= 100 )
        {
            throw std::runtime_error( "Direct DIVA driver (6 values): unexpected return with KORD(1) = " + std::to_string( kord[ 0 ] ) );
        }
        ::divaa( tspecs.data( ), y.data( ), f.data( ), kord.data( ), driver6Divaf, driver6Divao );
        calls++;
    }
    driver6Record = nullptr;
    record.finalPoint = makeRecord6( tspecs[ 0 ], y.data( ) );
    record.numberOfSteps = static_cast< long >( record.steps.size( ) );
    return record;
}

//! Makes a DIVA integrator on K6: one tolerance (velocityTolerance NaN, the old constructor) or two.
std::unique_ptr< DivaIntegrator<> > makeIntegrator6( const double positionTolerance, const double velocityTolerance )
{
    if( std::isnan( velocityTolerance ) )
    {
        return std::make_unique< DivaIntegrator<> >( &keplerStateDerivative6, 0.0, initialState6( ), initialStep, positionTolerance );
    }
    return std::make_unique< DivaIntegrator<> >(
            &keplerStateDerivative6, 0.0, initialState6( ), initialStep, positionTolerance, velocityTolerance );
}

//! Wrapper on K6 in the integrateTo mode (A1).
RunRecord6 runWrapper6A1( NumericalIntegrator< double, Eigen::VectorXd >& integrator )
{
    RunRecord6 record;
    const Eigen::VectorXd finalState = integrator.integrateTo( endTime( ), initialStep );
    record.finalPoint = makeRecord6( integrator.getCurrentIndependentVariable( ), finalState.data( ) );
    record.derivativeCalls = derivativeCounter;
    return record;
}

//! Wrapper on K6 in the stepping mode (A2): steps until t >= t_end.
RunRecord6 runWrapper6A2( NumericalIntegrator< double, Eigen::VectorXd >& integrator )
{
    RunRecord6 record;
    do
    {
        const Eigen::VectorXd state = integrator.performIntegrationStep( integrator.getNextStepSize( ) );
        record.steps.push_back( makeRecord6( integrator.getCurrentIndependentVariable( ), state.data( ) ) );
    } while( integrator.getCurrentIndependentVariable( ) < endTime( ) );
    record.finalPoint = record.steps.back( );
    record.derivativeCalls = derivativeCounter;
    record.numberOfSteps = static_cast< long >( record.steps.size( ) );
    return record;
}

//! Run of a DivaIntegrator on K6 (A1 or A2); the steps and derivative calls come from the integrator.
RunRecord6 runWrapper6( const int mode, const double positionTolerance, const double velocityTolerance )
{
    derivativeCounter = 0;
    std::unique_ptr< DivaIntegrator<> > integrator = makeIntegrator6( positionTolerance, velocityTolerance );
    RunRecord6 record = ( mode == 1 ) ? runWrapper6A1( *integrator ) : runWrapper6A2( *integrator );
    BOOST_CHECK_EQUAL( integrator->getNumberOfDerivativeCalls( ), derivativeCounter );
    if( mode == 2 )
    {
        BOOST_CHECK_EQUAL( integrator->getNumberOfSteps( ), record.numberOfSteps );
    }
    record.numberOfSteps = integrator->getNumberOfSteps( );
    return record;
}

//! Runs a DivaIntegrator with two tolerances on a problem of 6 values in steps until t >= tEnd.
std::vector< StepRecord6 > runSteps6( const std::function< Eigen::VectorXd( const double, const Eigen::VectorXd& ) >& derivative,
                                      const Eigen::VectorXd& state,
                                      const double tEnd,
                                      const double positionTolerance,
                                      const double velocityTolerance )
{
    DivaIntegrator<> integrator( derivative, 0.0, state, initialStep, positionTolerance, velocityTolerance );
    std::vector< StepRecord6 > steps;
    do
    {
        const Eigen::VectorXd newState = integrator.performIntegrationStep( integrator.getNextStepSize( ) );
        steps.push_back( makeRecord6( integrator.getCurrentIndependentVariable( ), newState.data( ) ) );
    } while( integrator.getCurrentIndependentVariable( ) < tEnd );
    return steps;
}

bool sameSteps6( const std::vector< StepRecord6 >& a, const std::vector< StepRecord6 >& b )
{
    if( a.size( ) != b.size( ) )
    {
        return false;
    }
    for( std::size_t k = 0; k < a.size( ); k++ )
    {
        if( !sameBits6( a[ k ], b[ k ] ) )
        {
            return false;
        }
    }
    return true;
}

}  // namespace

BOOST_AUTO_TEST_SUITE( test_diva_integrator )

//! Test A: wrapper against the direct driver, bit for bit; driver run 1 against run 3.
BOOST_AUTO_TEST_CASE( testDivaBitForBitWithDirectDriver )
{
    for( const double tolerance: tolerances )
    {
        // A1: integrateTo mode.
        const RunRecord driver1 = runDriver( 1, tolerance );
        const RunRecord wrapper = runWrapperA1( tolerance );
        const RunRecord driver3 = runDriver( 1, tolerance );
        checkSameRun( driver1, wrapper, false, "A1 driver/wrapper tol " + text17( tolerance ) );
        checkSameRun( driver1, driver3, true, "A1 driver run 1/run 3 tol " + text17( tolerance ) );
        BOOST_CHECK_EQUAL( bitsOf( wrapper.finalPoint.t ), bitsOf( endTime( ) ) );
        BOOST_TEST_MESSAGE( "A1 tol " << tolerance << ": steps " << wrapper.numberOfSteps << ", derivative calls " << wrapper.derivativeCalls
                                      << ", final " << describe( wrapper.finalPoint ) << "; driver recorded steps " << driver1.steps.size( )
                                      << "; last recorded step equal by bits to the final point: "
                                      << ( sameBits( driver1.steps.back( ), driver1.finalPoint ) ? "yes" : "no" ) );

        // A2: stepping mode.
        const RunRecord driverStep1 = runDriver( 2, tolerance );
        const RunRecord wrapperStep = runWrapperA2( tolerance );
        const RunRecord driverStep3 = runDriver( 2, tolerance );
        checkSameRun( driverStep1, wrapperStep, true, "A2 driver/wrapper tol " + text17( tolerance ) );
        checkSameRun( driverStep1, driverStep3, true, "A2 driver run 1/run 3 tol " + text17( tolerance ) );

        // getNextStepSize( ) after step k against t_(k+1) - t_k (the next step) and t_k - t_(k-1) (the step taken).
        long equalToNext = 0;
        long equalToTaken = 0;
        long equalToDriverTspecs2 = 0;
        const std::vector< StepRecord >& steps = wrapperStep.steps;
        for( std::size_t k = 0; k < steps.size( ); k++ )
        {
            const double h = wrapperStep.stepSizes[ k ];
            const double taken = steps[ k ].t - ( ( k == 0 ) ? 0.0 : steps[ k - 1 ].t );
            if( h == taken )
            {
                equalToTaken++;
            }
            if( k + 1 < steps.size( ) && h == steps[ k + 1 ].t - steps[ k ].t )
            {
                equalToNext++;
            }
            if( k < driverStep1.stepSizes.size( ) && h == driverStep1.stepSizes[ k ] )
            {
                equalToDriverTspecs2++;
            }
        }
        BOOST_TEST_MESSAGE( "A2 tol " << tolerance << ": steps " << wrapperStep.numberOfSteps << ", derivative calls "
                                      << wrapperStep.derivativeCalls << ", last " << describe( wrapperStep.finalPoint )
                                      << "; getNextStepSize( ) equal to the step just taken: " << equalToTaken << " of " << steps.size( )
                                      << ", equal to the next step: " << equalToNext << " of " << steps.size( ) - 1
                                      << ", equal to TSPECS(2) in DIVAO of the driver: " << equalToDriverTspecs2 );
    }
}

//! Test B: Kepler against the exact solution, through createIntegrator.
BOOST_AUTO_TEST_CASE( testDivaKeplerAccuracy )
{
    CerrCapture warnings;

    std::vector< double > maximumPositionErrors;
    std::vector< double > finalPositionErrors;
    const double initialEnergy = energy( initialState( ) );
    const auto makeIntegrator = []( const double tolerance ) {
        return numerical_integrators::createIntegrator< double, Eigen::VectorXd >(
                &keplerStateDerivative, initialState( ), 0.0, std::make_shared< DivaSettings< double > >( initialStep, tolerance ) );
    };
    for( const double tolerance: tolerances )
    {
        long steps = 0;
        long derivativeCalls = 0;
        double maximumPositionError = 0.0;
        {
            derivativeCounter = 0;
            const auto integrator = makeIntegrator( tolerance );
            while( integrator->getCurrentIndependentVariable( ) < endTime( ) )
            {
                const Eigen::VectorXd state = integrator->performIntegrationStep( integrator->getNextStepSize( ) );
                const double t = integrator->getCurrentIndependentVariable( );
                maximumPositionError = std::max( maximumPositionError, ( state.segment( 0, 2 ) - exactState( t ).segment( 0, 2 ) ).norm( ) );
                steps++;
            }
            derivativeCalls = derivativeCounter;
        }

        derivativeCounter = 0;
        const auto integrator = makeIntegrator( tolerance );
        const Eigen::VectorXd finalState = integrator->integrateTo( endTime( ), initialStep );
        const Eigen::Vector4d exact = exactState( endTime( ) );
        const double positionError = ( finalState.segment( 0, 2 ) - exact.segment( 0, 2 ) ).norm( );
        const double velocityError = ( finalState.segment( 2, 2 ) - exact.segment( 2, 2 ) ).norm( );
        const double energyError = energy( finalState ) - initialEnergy;
        maximumPositionErrors.push_back( maximumPositionError );
        finalPositionErrors.push_back( positionError );

        BOOST_TEST_MESSAGE( "B tol " << tolerance << ": stepping mode: steps " << steps << ", derivative calls " << derivativeCalls
                                     << ", maximum position error " << text17( maximumPositionError ) << "; integrateTo: derivative calls "
                                     << derivativeCounter << ", position error at t_end " << text17( positionError )
                                     << ", velocity error at t_end " << text17( velocityError ) << ", energy error at t_end "
                                     << text17( energyError ) );
    }
    warnings.restore( );

    BOOST_CHECK_LT( maximumPositionErrors[ 1 ], maximumPositionErrors[ 0 ] );
    BOOST_CHECK_LT( maximumPositionErrors[ 2 ], maximumPositionErrors[ 1 ] );
    BOOST_CHECK_LT( finalPositionErrors[ 1 ], finalPositionErrors[ 0 ] );
    BOOST_CHECK_LT( finalPositionErrors[ 2 ], finalPositionErrors[ 1 ] );
    BOOST_CHECK_LT( finalPositionErrors[ 2 ], 1.0E-6 );
    BOOST_CHECK_MESSAGE( warnings.str( ).empty( ), "DIVA warnings: " + warnings.str( ) );
}

//! Test C: end time to the last bit, forward and backward.
BOOST_AUTO_TEST_CASE( testDivaExactEndTime )
{
    const double tolerance = 1.0E-12;
    Eigen::VectorXd stateAtEnd;
    {
        // C1
        DivaIntegrator<> integrator( &keplerStateDerivative, 0.0, initialState( ), initialStep, tolerance );
        stateAtEnd = integrator.integrateTo( endTime( ), initialStep );
        BOOST_CHECK_EQUAL( bitsOf( integrator.getCurrentIndependentVariable( ) ), bitsOf( endTime( ) ) );
    }
    {
        // C2 backward
        DivaIntegrator<> integrator( &keplerStateDerivative, endTime( ), stateAtEnd, -initialStep, tolerance );
        const Eigen::VectorXd state = integrator.integrateTo( 0.0, -initialStep );
        const double t = integrator.getCurrentIndependentVariable( );
        BOOST_CHECK_EQUAL( bitsOf( t ), bitsOf( 0.0 ) );
        BOOST_CHECK( !std::signbit( t ) );
        const double positionError = std::sqrt( ( state( 0 ) - 0.9 ) * ( state( 0 ) - 0.9 ) + state( 1 ) * state( 1 ) );
        BOOST_TEST_MESSAGE( "C2: final t " << text17( t ) << ", position error against (0.9, 0) " << text17( positionError ) << ", state "
                                           << describe( makeRecord( t, state ) ) );
        BOOST_CHECK_LT( positionError, 1.0E-6 );
    }
    {
        // C3
        DivaIntegrator<> integrator( &keplerStateDerivative, 0.0, initialState( ), initialStep, tolerance );
        const double firstEnd = std::nextafter( 3.0, 4.0 );
        integrator.integrateTo( firstEnd, initialStep );
        BOOST_CHECK_EQUAL( bitsOf( integrator.getCurrentIndependentVariable( ) ), bitsOf( firstEnd ) );
        integrator.integrateTo( endTime( ), initialStep );
        BOOST_CHECK_EQUAL( bitsOf( integrator.getCurrentIndependentVariable( ) ), bitsOf( endTime( ) ) );
        BOOST_CHECK_NO_THROW( integrator.performIntegrationStep( integrator.getNextStepSize( ) ) );
        BOOST_CHECK_GT( integrator.getCurrentIndependentVariable( ), endTime( ) );
        BOOST_TEST_MESSAGE( "C3: t after the extra step " << text17( integrator.getCurrentIndependentVariable( ) ) );
    }
}

//! Only one DIVA integrator can be active.
BOOST_AUTO_TEST_CASE( testDivaSecondInstance )
{
    std::unique_ptr< DivaIntegrator<> > first =
            std::make_unique< DivaIntegrator<> >( &keplerStateDerivative, 0.0, initialState( ), initialStep, 1.0E-10 );
    DivaIntegrator<> second( &keplerStateDerivative, 0.0, initialState( ), initialStep, 1.0E-10 );
    first->performIntegrationStep( initialStep );
    try
    {
        second.performIntegrationStep( initialStep );
        BOOST_ERROR( "The second DIVA integrator did not throw." );
    }
    catch( const std::runtime_error& error )
    {
        BOOST_CHECK( std::string( error.what( ) ).find( "another DIVA integrator is active" ) != std::string::npos );
    }
    first.reset( );
    BOOST_CHECK_NO_THROW( second.performIntegrationStep( initialStep ) );
    BOOST_CHECK_NO_THROW( second.performIntegrationStep( second.getNextStepSize( ) ) );
    BOOST_CHECK_GT( second.getCurrentIndependentVariable( ), 0.0 );
}

//! Types other than double and an Eigen state of double give a run-time error in createIntegrator.
BOOST_AUTO_TEST_CASE( testDivaUnsupportedTypes )
{
    typedef Eigen::Matrix< long double, Eigen::Dynamic, 1 > LongDoubleVector;
    std::function< LongDoubleVector( const double, const LongDoubleVector& ) > derivative = []( const double, const LongDoubleVector& state ) {
        return LongDoubleVector( state );
    };
    try
    {
        numerical_integrators::createIntegrator< double, LongDoubleVector >(
                derivative, LongDoubleVector::Zero( 4 ), 0.0, std::make_shared< DivaSettings< double > >( initialStep, 1.0E-10 ) );
        BOOST_ERROR( "createIntegrator did not throw for long double." );
    }
    catch( const std::runtime_error& error )
    {
        BOOST_CHECK( std::string( error.what( ) ).find( "DIVA" ) != std::string::npos );
    }
}

//! Input checks.
BOOST_AUTO_TEST_CASE( testDivaInputChecks )
{
    const double nan = std::numeric_limits< double >::quiet_NaN( );
    for( const double tolerance: { 0.0, -1.0E-10, nan } )
    {
        BOOST_CHECK_THROW( DivaIntegrator<>( &keplerStateDerivative, 0.0, initialState( ), initialStep, tolerance ), std::runtime_error );
    }
    for( const double step: { 0.0, nan } )
    {
        BOOST_CHECK_THROW( DivaIntegrator<>( &keplerStateDerivative, 0.0, initialState( ), step, 1.0E-10 ), std::runtime_error );
    }
}

//! An exception in the derivative function comes out of the step; the integrator then refuses to continue.
BOOST_AUTO_TEST_CASE( testDivaDerivativeException )
{
    std::function< Eigen::VectorXd( const double, const Eigen::VectorXd& ) > throwingDerivative = []( const double t,
                                                                                                    const Eigen::VectorXd& state ) {
        if( t > 1.0 )
        {
            throw std::runtime_error( "test derivative" );
        }
        return keplerStateDerivative( t, state );
    };
    {
        DivaIntegrator<> integrator( throwingDerivative, 0.0, initialState( ), initialStep, 1.0E-10 );
        bool thrown = false;
        double stepSize = initialStep;
        for( int k = 0; k < 10000 && !thrown; k++ )
        {
            try
            {
                integrator.performIntegrationStep( stepSize );
                stepSize = integrator.getNextStepSize( );
            }
            catch( const std::runtime_error& error )
            {
                thrown = true;
                BOOST_CHECK_EQUAL( std::string( error.what( ) ), "test derivative" );
            }
        }
        BOOST_CHECK( thrown );
        try
        {
            integrator.performIntegrationStep( stepSize );
            BOOST_ERROR( "No exception after an earlier DIVA error." );
        }
        catch( const std::runtime_error& error )
        {
            BOOST_CHECK( std::string( error.what( ) ).find( "an earlier DIVA error" ) != std::string::npos );
        }
    }
    // A new integrator after the error gives the A2 record of tol 1E-10 by bits.
    const RunRecord driver = runDriver( 2, 1.0E-10 );
    const RunRecord wrapper = runWrapperA2( 1.0E-10 );
    checkSameRun( driver, wrapper, true, "A2 after a derivative exception" );
}

//! A tolerance that DIVA cannot meet gives a DIVA message and an exception.
BOOST_AUTO_TEST_CASE( testDivaMessage )
{
    DivaIntegrator<> integrator( &keplerStateDerivative, 0.0, initialState( ), initialStep, 1.0E-30 );
    CerrCapture warnings;
    bool thrown = false;
    std::string message;
    double stepSize = initialStep;
    long k = 0;
    for( ; k < 100000 && !thrown; k++ )
    {
        try
        {
            integrator.performIntegrationStep( stepSize );
            stepSize = integrator.getNextStepSize( );
        }
        catch( const std::runtime_error& error )
        {
            thrown = true;
            message = error.what( );
        }
    }
    warnings.restore( );
    BOOST_CHECK( thrown );
    BOOST_CHECK( message.find( "DIVA message index" ) != std::string::npos );
    BOOST_TEST_MESSAGE( "Tolerance 1E-30: exception after " << k << " calls: " << message << "; warnings: " << warnings.str( ) );
}

//! No rollback; modifyCurrentState accepts only the current state.
BOOST_AUTO_TEST_CASE( testDivaRollbackAndModify )
{
    DivaIntegrator<> integrator( &keplerStateDerivative, 0.0, initialState( ), initialStep, 1.0E-10 );
    integrator.performIntegrationStep( initialStep );
    BOOST_CHECK_THROW( integrator.rollbackToPreviousState( ), std::runtime_error );
    const Eigen::VectorXd state = integrator.getCurrentState( );
    BOOST_CHECK_NO_THROW( integrator.modifyCurrentState( state ) );
    Eigen::VectorXd changed = state;
    changed( 0 ) += 1.0E-3;
    BOOST_CHECK_THROW( integrator.modifyCurrentState( changed ), std::runtime_error );
}

//! T1: two groups with equal tolerances give the bits of one group (old constructor, new constructor, direct
//! driver with two groups).
BOOST_AUTO_TEST_CASE( testDivaEqualTolerancesGiveOldBits )
{
    const double nan = std::numeric_limits< double >::quiet_NaN( );
    for( const double tolerance: tolerances )
    {
        for( const int mode: { 1, 2 } )
        {
            const std::string name = std::string( ( mode == 1 ) ? "T1 A1" : "T1 A2" ) + " tol " + text17( tolerance );
            const RunRecord6 oldConstructor = runWrapper6( mode, tolerance, nan );
            const RunRecord6 newConstructor = runWrapper6( mode, tolerance, tolerance );
            const RunRecord6 driver = runDriver6( mode, tolerance, tolerance );
            checkSameRun6( oldConstructor, newConstructor, mode == 2, name + " old/new constructor" );
            checkSameRun6( oldConstructor, driver, mode == 2, name + " old constructor/driver" );
            if( mode == 1 )
            {
                BOOST_CHECK_EQUAL( bitsOf( newConstructor.finalPoint.t ), bitsOf( endTime( ) ) );
            }
            BOOST_TEST_MESSAGE( name << ": steps " << newConstructor.numberOfSteps << ", derivative calls " << newConstructor.derivativeCalls
                                     << ", final " << describe6( newConstructor.finalPoint ) );
        }
    }
}

//! T2: the wrapper against the direct driver with two groups; an exchange of the two tolerances is visible.
BOOST_AUTO_TEST_CASE( testDivaTwoTolerancesBitForBitWithDirectDriver )
{
    const std::vector< std::pair< double, double > > pairs = { { 1.0E-9, 1.0E-11 }, { 1.0E-11, 1.0E-9 } };
    std::vector< RunRecord6 > stepRecords;
    for( const std::pair< double, double >& tolerancePair: pairs )
    {
        for( const int mode: { 1, 2 } )
        {
            const std::string name = std::string( ( mode == 1 ) ? "T2 A1" : "T2 A2" ) + " tolP " + text17( tolerancePair.first ) + " tolV " +
                    text17( tolerancePair.second );
            const RunRecord6 driver1 = runDriver6( mode, tolerancePair.first, tolerancePair.second );
            RunRecord6 wrapper;
            {
                wrapper = runWrapper6( mode, tolerancePair.first, tolerancePair.second );
            }
            const RunRecord6 driver3 = runDriver6( mode, tolerancePair.first, tolerancePair.second );
            checkSameRun6( driver1, wrapper, mode == 2, name + " driver/wrapper" );
            checkSameRun6( driver1, driver3, true, name + " driver run 1/run 3" );
            if( mode == 2 )
            {
                stepRecords.push_back( wrapper );
            }
            BOOST_TEST_MESSAGE( name << ": steps " << wrapper.numberOfSteps << ", derivative calls " << wrapper.derivativeCalls << ", final "
                                     << describe6( wrapper.finalPoint ) );
        }
    }
    BOOST_CHECK_MESSAGE( !sameSteps6( stepRecords[ 0 ].steps, stepRecords[ 1 ].steps ),
                         "T2: the A2 records of ( 1E-9, 1E-11 ) and ( 1E-11, 1E-9 ) are equal" );
}

//! T3: the Kepler matrix: K6 against the exact solution for 4 x 4 pairs of tolerances, through createIntegrator.
BOOST_AUTO_TEST_CASE( testDivaTwoTolerancesKeplerMatrix )
{
    const std::vector< double > matrixTolerances = { 1.0E-6, 1.0E-8, 1.0E-10, 1.0E-12 };
    const double initialEnergy = energy6( initialState6( ) );
    const auto makeIntegrator = []( const double positionTolerance, const double velocityTolerance ) {
        return numerical_integrators::createIntegrator< double, Eigen::VectorXd >(
                &keplerStateDerivative6,
                initialState6( ),
                0.0,
                std::make_shared< DivaSettings< double > >( initialStep, positionTolerance, velocityTolerance ) );
    };
    // [ position tolerance index ][ velocity tolerance index ]
    std::vector< std::vector< double > > maximumPositionErrors( 4, std::vector< double >( 4, 0.0 ) );
    std::vector< std::vector< double > > finalPositionErrors( 4, std::vector< double >( 4, 0.0 ) );
    CerrCapture warnings;
    bool exceptionThrown = false;
    for( std::size_t p = 0; p < matrixTolerances.size( ); p++ )
    {
        for( std::size_t v = 0; v < matrixTolerances.size( ); v++ )
        {
            try
            {
                long steps = 0;
                long derivativeCalls = 0;
                double maximumPositionError = 0.0;
                {
                    derivativeCounter = 0;
                    const auto integrator = makeIntegrator( matrixTolerances[ p ], matrixTolerances[ v ] );
                    while( integrator->getCurrentIndependentVariable( ) < endTime( ) )
                    {
                        const Eigen::VectorXd state = integrator->performIntegrationStep( integrator->getNextStepSize( ) );
                        const double t = integrator->getCurrentIndependentVariable( );
                        maximumPositionError =
                                std::max( maximumPositionError, ( state.segment( 0, 3 ) - exactState6( t ).segment( 0, 3 ) ).norm( ) );
                        steps++;
                    }
                    derivativeCalls = derivativeCounter;
                }
                derivativeCounter = 0;
                const auto integrator = makeIntegrator( matrixTolerances[ p ], matrixTolerances[ v ] );
                const Eigen::VectorXd finalState = integrator->integrateTo( endTime( ), initialStep );
                const Eigen::VectorXd exact = exactState6( endTime( ) );
                const double positionError = ( finalState.segment( 0, 3 ) - exact.segment( 0, 3 ) ).norm( );
                const double velocityError = ( finalState.segment( 3, 3 ) - exact.segment( 3, 3 ) ).norm( );
                const double energyError = energy6( finalState ) - initialEnergy;
                maximumPositionErrors[ p ][ v ] = maximumPositionError;
                finalPositionErrors[ p ][ v ] = positionError;
                BOOST_TEST_MESSAGE( "T3 tolP " << text17( matrixTolerances[ p ] ) << " tolV " << text17( matrixTolerances[ v ] )
                                               << ": stepping mode: steps " << steps << ", derivative calls " << derivativeCalls
                                               << ", maximum position error " << text17( maximumPositionError )
                                               << "; integrateTo: derivative calls " << derivativeCounter << ", position error at t_end "
                                               << text17( positionError ) << ", velocity error at t_end " << text17( velocityError )
                                               << ", energy error at t_end " << text17( energyError ) );
            }
            catch( const std::runtime_error& error )
            {
                exceptionThrown = true;
                BOOST_ERROR( "T3 tolP " + text17( matrixTolerances[ p ] ) + " tolV " + text17( matrixTolerances[ v ] ) + ": " + error.what( ) );
            }
        }
    }
    warnings.restore( );
    BOOST_CHECK( !exceptionThrown );
    for( std::size_t k = 1; k < matrixTolerances.size( ); k++ )
    {
        // (i) tolP = 1E-6, tolV decreases; (ii) tolV = 1E-6, tolP decreases.
        BOOST_CHECK_LT( finalPositionErrors[ 0 ][ k ], finalPositionErrors[ 0 ][ k - 1 ] );
        BOOST_CHECK_LT( maximumPositionErrors[ 0 ][ k ], maximumPositionErrors[ 0 ][ k - 1 ] );
        BOOST_CHECK_LT( finalPositionErrors[ k ][ 0 ], finalPositionErrors[ k - 1 ][ 0 ] );
        BOOST_CHECK_LT( maximumPositionErrors[ k ][ 0 ], maximumPositionErrors[ k - 1 ][ 0 ] );
    }
    // (iii) sanity bound.
    BOOST_CHECK_LT( finalPositionErrors[ 3 ][ 3 ], 1.0E-6 );
    // (iv) no DIVA warning (a DIVA error gives an exception above).
    BOOST_CHECK_MESSAGE( warnings.str( ).empty( ), "T3: DIVA warnings: " + warnings.str( ) );
}

//! T4: each tolerance goes to its equations. An equation with f = 0 has an error ratio of 0 for each tolerance.
BOOST_AUTO_TEST_CASE( testDivaTolerancesGoToTheCorrectEquations )
{
    const double tEnd = 20.0;
    // Problem P: only the position values 1 and 2 change.
    std::function< Eigen::VectorXd( const double, const Eigen::VectorXd& ) > derivativeP = []( const double, const Eigen::VectorXd& y ) {
        Eigen::VectorXd f = Eigen::VectorXd::Zero( 6 );
        f( 0 ) = y( 1 );
        f( 1 ) = -y( 0 );
        return f;
    };
    // Problem Q: only the velocity values 4 and 5 change.
    std::function< Eigen::VectorXd( const double, const Eigen::VectorXd& ) > derivativeQ = []( const double, const Eigen::VectorXd& y ) {
        Eigen::VectorXd f = Eigen::VectorXd::Zero( 6 );
        f( 3 ) = y( 4 );
        f( 4 ) = -y( 3 );
        return f;
    };
    Eigen::VectorXd stateP( 6 );
    stateP << 1.0, 0.0, 0.0, 0.5, 0.5, 0.5;
    Eigen::VectorXd stateQ( 6 );
    stateQ << 0.5, 0.5, 0.5, 1.0, 0.0, 0.0;

    // P: the velocity tolerance has no effect.
    const std::vector< StepRecord6 > p93 = runSteps6( derivativeP, stateP, tEnd, 1.0E-9, 1.0E-3 );
    const std::vector< StepRecord6 > p912 = runSteps6( derivativeP, stateP, tEnd, 1.0E-9, 1.0E-12 );
    const std::vector< StepRecord6 > p63 = runSteps6( derivativeP, stateP, tEnd, 1.0E-6, 1.0E-3 );
    BOOST_CHECK( sameSteps6( p93, p912 ) );
    BOOST_CHECK_LT( p63.size( ), p93.size( ) );
    const StepRecord6& lastP = p93.back( );
    const double errorP1 = std::fabs( lastP.y[ 0 ] - std::cos( lastP.t ) );
    const double errorP2 = std::fabs( lastP.y[ 1 ] + std::sin( lastP.t ) );
    BOOST_CHECK_LT( errorP1, 1.0E-6 );
    BOOST_CHECK_LT( errorP2, 1.0E-6 );
    BOOST_TEST_MESSAGE( "T4 P: steps ( 1E-9, 1E-3 ) " << p93.size( ) << ", ( 1E-9, 1E-12 ) " << p912.size( ) << ", ( 1E-6, 1E-3 ) " << p63.size( )
                                                     << "; records ( 1E-9, 1E-3 ) and ( 1E-9, 1E-12 ) equal by bits: "
                                                     << ( sameSteps6( p93, p912 ) ? "yes" : "no" ) << "; at t = " << text17( lastP.t )
                                                     << ": |y1 - cos t| = " << text17( errorP1 ) << ", |y2 + sin t| = " << text17( errorP2 ) );

    // Q: the position tolerance has no effect.
    const std::vector< StepRecord6 > q39 = runSteps6( derivativeQ, stateQ, tEnd, 1.0E-3, 1.0E-9 );
    const std::vector< StepRecord6 > q129 = runSteps6( derivativeQ, stateQ, tEnd, 1.0E-12, 1.0E-9 );
    const std::vector< StepRecord6 > q36 = runSteps6( derivativeQ, stateQ, tEnd, 1.0E-3, 1.0E-6 );
    BOOST_CHECK( sameSteps6( q39, q129 ) );
    BOOST_CHECK_LT( q36.size( ), q39.size( ) );
    const StepRecord6& lastQ = q39.back( );
    const double errorQ4 = std::fabs( lastQ.y[ 3 ] - std::cos( lastQ.t ) );
    const double errorQ5 = std::fabs( lastQ.y[ 4 ] + std::sin( lastQ.t ) );
    BOOST_CHECK_LT( errorQ4, 1.0E-6 );
    BOOST_CHECK_LT( errorQ5, 1.0E-6 );
    BOOST_TEST_MESSAGE( "T4 Q: steps ( 1E-3, 1E-9 ) " << q39.size( ) << ", ( 1E-12, 1E-9 ) " << q129.size( ) << ", ( 1E-3, 1E-6 ) " << q36.size( )
                                                     << "; records ( 1E-3, 1E-9 ) and ( 1E-12, 1E-9 ) equal by bits: "
                                                     << ( sameSteps6( q39, q129 ) ? "yes" : "no" ) << "; at t = " << text17( lastQ.t )
                                                     << ": |y4 - cos t| = " << text17( errorQ4 ) << ", |y5 + sin t| = " << text17( errorQ5 ) );
}

//! T5: bad input and settings, clone( ) and a matrix state.
BOOST_AUTO_TEST_CASE( testDivaTwoTolerancesInputAndSettings )
{
    const double nan = std::numeric_limits< double >::quiet_NaN( );
    const double infinity = std::numeric_limits< double >::infinity( );

    // (i) bad tolerances.
    long throwsForBadTolerance = 0;
    for( const double bad: { 0.0, -1.0E-10, nan, infinity } )
    {
        BOOST_CHECK_THROW( DivaIntegrator<>( &keplerStateDerivative6, 0.0, initialState6( ), initialStep, bad, 1.0E-11 ), std::runtime_error );
        BOOST_CHECK_THROW( DivaIntegrator<>( &keplerStateDerivative6, 0.0, initialState6( ), initialStep, 1.0E-9, bad ), std::runtime_error );
        for( const bool position: { true, false } )
        {
            try
            {
                DivaIntegrator<>( &keplerStateDerivative6, 0.0, initialState6( ), initialStep, position ? bad : 1.0E-9, position ? 1.0E-11 : bad );
            }
            catch( const std::runtime_error& error )
            {
                const std::string expected = position ? "position error tolerance" : "velocity error tolerance";
                BOOST_CHECK( std::string( error.what( ) ).find( expected ) != std::string::npos );
                throwsForBadTolerance++;
            }
        }
    }
    BOOST_CHECK_EQUAL( throwsForBadTolerance, 8 );

    // (ii) state sizes that are not 6 N.
    std::function< Eigen::VectorXd( const double, const Eigen::VectorXd& ) > identity = []( const double, const Eigen::VectorXd& state ) {
        return Eigen::VectorXd( state );
    };
    long throwsForSize = 0;
    for( const int size: { 3, 4, 7, 9 } )
    {
        try
        {
            DivaIntegrator<>( identity, 0.0, Eigen::VectorXd::Ones( size ), initialStep, 1.0E-9, 1.0E-11 );
            BOOST_ERROR( "T5: no exception for a state of " + std::to_string( size ) + " values" );
        }
        catch( const std::runtime_error& error )
        {
            BOOST_CHECK( std::string( error.what( ) ).find( "6 N values" ) != std::string::npos );
            throwsForSize++;
        }
    }

    // (iii) createIntegrator with the 4-value state.
    std::string createMessage;
    try
    {
        numerical_integrators::createIntegrator< double, Eigen::VectorXd >(
                &keplerStateDerivative, initialState( ), 0.0, std::make_shared< DivaSettings< double > >( initialStep, 1.0E-9, 1.0E-11 ) );
        BOOST_ERROR( "T5: createIntegrator did not throw for a state of 4 values" );
    }
    catch( const std::runtime_error& error )
    {
        createMessage = error.what( );
    }
    BOOST_CHECK( createMessage.find( "6 N values" ) != std::string::npos );

    // (iv) clone( ).
    const DivaSettings< double > oneTolerance( initialStep, 1.0E-10 );
    const DivaSettings< double > twoTolerances( initialStep, 1.0E-9, 1.0E-11 );
    const std::shared_ptr< DivaSettings< double > > oneClone =
            std::dynamic_pointer_cast< DivaSettings< double > >( oneTolerance.clone( ) );
    const std::shared_ptr< DivaSettings< double > > twoClone =
            std::dynamic_pointer_cast< DivaSettings< double > >( twoTolerances.clone( ) );
    BOOST_REQUIRE( oneClone != nullptr );
    BOOST_REQUIRE( twoClone != nullptr );
    BOOST_CHECK( !oneClone->separateTolerances_ );
    BOOST_CHECK_EQUAL( bitsOf( oneClone->absoluteErrorTolerance_ ), bitsOf( 1.0E-10 ) );
    BOOST_CHECK_EQUAL( bitsOf( oneClone->initialTimeStep_ ), bitsOf( initialStep ) );
    BOOST_CHECK( twoClone->separateTolerances_ );
    BOOST_CHECK_EQUAL( bitsOf( twoClone->positionErrorTolerance_ ), bitsOf( 1.0E-9 ) );
    BOOST_CHECK_EQUAL( bitsOf( twoClone->velocityErrorTolerance_ ), bitsOf( 1.0E-11 ) );
    BOOST_CHECK_EQUAL( bitsOf( twoClone->initialTimeStep_ ), bitsOf( initialStep ) );
    BOOST_CHECK( std::isnan( twoClone->absoluteErrorTolerance_ ) );
    const RunRecord6 driver = runDriver6( 1, 1.0E-9, 1.0E-11 );
    RunRecord6 fromClone;
    {
        derivativeCounter = 0;
        const auto integrator = numerical_integrators::createIntegrator< double, Eigen::VectorXd >(
                &keplerStateDerivative6, initialState6( ), 0.0, twoClone );
        fromClone = runWrapper6A1( *integrator );
        fromClone.numberOfSteps = driver.numberOfSteps;  // createIntegrator gives no step count; A1 compares calls and bits.
    }
    checkSameRun6( driver, fromClone, false, "T5 clone A1" );

    // (v) a 6 x 2 matrix state takes one step.
    Eigen::MatrixXd matrixState( 6, 2 );
    matrixState.col( 0 ) = initialState6( );
    matrixState.col( 1 ) = initialState6( );
    double matrixTime = 0.0;
    const auto matrixStep = [ & ]( ) {
        DivaIntegrator< double, Eigen::MatrixXd > matrixIntegrator( &keplerMatrixDerivative, 0.0, matrixState, initialStep, 1.0E-9, 1.0E-11 );
        matrixIntegrator.performIntegrationStep( initialStep );
        matrixTime = matrixIntegrator.getCurrentIndependentVariable( );
    };
    BOOST_CHECK_NO_THROW( matrixStep( ) );
    BOOST_CHECK_GT( matrixTime, 0.0 );

    BOOST_TEST_MESSAGE( "T5: exceptions for bad tolerances " << throwsForBadTolerance << " of 8, for state sizes 3, 4, 7, 9: " << throwsForSize
                                                            << " of 4; createIntegrator with 4 values: " << createMessage
                                                            << "; clone A1: derivative calls " << fromClone.derivativeCalls << ", final "
                                                            << describe6( fromClone.finalPoint ) << "; 6 x 2 matrix: t after one step "
                                                            << text17( matrixTime ) );
}

//! T6: two bodies (12 values): each body gets the same steps as one body alone.
BOOST_AUTO_TEST_CASE( testDivaTwoTolerancesTwoBodies )
{
    const RunRecord6 oneBody = runDriver6( 2, 1.0E-9, 1.0E-11 );
    Eigen::VectorXd state( 12 );
    state << initialState6( ), initialState6( );
    const auto integrator = numerical_integrators::createIntegrator< double, Eigen::VectorXd >(
            &keplerStateDerivative12, state, 0.0, std::make_shared< DivaSettings< double > >( initialStep, 1.0E-9, 1.0E-11 ) );
    std::vector< StepRecord6 > steps;
    long firstStepWithDifferentHalves = 0;
    do
    {
        const Eigen::VectorXd newState = integrator->performIntegrationStep( integrator->getNextStepSize( ) );
        steps.push_back( makeRecord6( integrator->getCurrentIndependentVariable( ), newState.data( ) ) );
        if( firstStepWithDifferentHalves == 0 && std::memcmp( newState.data( ), newState.data( ) + 6, 6 * sizeof( double ) ) != 0 )
        {
            firstStepWithDifferentHalves = static_cast< long >( steps.size( ) );
        }
    } while( integrator->getCurrentIndependentVariable( ) < endTime( ) );
    BOOST_CHECK_EQUAL( firstStepWithDifferentHalves, 0 );
    RunRecord6 twoBodies;
    twoBodies.steps = steps;
    twoBodies.finalPoint = steps.back( );
    twoBodies.numberOfSteps = static_cast< long >( steps.size( ) );
    twoBodies.derivativeCalls = oneBody.derivativeCalls;  // the derivative calls are not compared here.
    checkSameRun6( oneBody, twoBodies, true, "T6 two bodies/one body" );
    BOOST_TEST_MESSAGE( "T6: steps " << steps.size( ) << " (one body: " << oneBody.numberOfSteps
                                     << "), first step with different halves: " << firstStepWithDifferentHalves << " (0: none), last "
                                     << describe6( steps.back( ) ) );
}

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests
}  // namespace tudat
