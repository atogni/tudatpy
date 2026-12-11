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
 */

#define BOOST_TEST_MAIN

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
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

BOOST_AUTO_TEST_SUITE_END( )

}  // namespace unit_tests
}  // namespace tudat
