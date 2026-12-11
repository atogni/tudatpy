/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    Calls of the C functions of DIVA (MATH77). See divaIntegrator.h for the source, the references and the limits.
 *    Section numbers below are of MATH77 Chapter 14.1 (July 11, 2015).
 */

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "tudat/math/integrators/divaIntegrator.h"

// Prototypes of the C functions of DIVA (from third_parties/diva/diva.h and mess.h; CHAR_INT is written as
// char*, int). C++ code must not include the C headers of DIVA: fcrt.h defines macros such as max and min.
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

namespace
{

using tudat::numerical_integrators::DivaCore;

//! Token: the DivaCore that may call DIVA. Only one DivaCore can hold it (DIVA has global state).
std::atomic< const DivaCore* > divaToken( nullptr );

//! The DivaCore that is in a call of diva or divaa now (for the two C call-backs).
DivaCore* activeCore = nullptr;

//! Distance of the far output points from the initial time (M3.3 of the plan of wu-679).
const double farDistance = 1.0E+150;

//! Bound for |t| and |h| (with farDistance, the products of DIVA stay below the largest double).
const double inputBound = 1.0E+100;

std::string toText( const double value )
{
    std::ostringstream stream;
    stream << std::setprecision( 17 ) << value;
    return stream.str( );
}

//! Text of the DIVA message indices that stop this integrator (Chapter 14.1, Section E).
std::string divaMessageText( const long index )
{
    switch( index )
    {
        case 2:
            return "the local error tolerance is apparently too small (DIVA would change the tolerance; this "
                   "integrator does not accept this)";
        case 11:
            return "the step length is less than the minimum step length at the end of the starting phase";
        case 12:
            return "DIVA must take a step smaller than the minimum step length to keep the requested local error";
        case 13:
            return "the new output point is before the last one, or it has the same index and the same value";
        case 21:
            return "the step length is so small that t + h is equal to t";
        case 22:
            return "a local error tolerance of zero was requested";
        case 23:
            return "DIVA stopped; the DIVA message before this one gives the reason";
        case 24:
            return "an option is not possible, is not correct, or the storage is not sufficient";
        default:
            return "this message index is not in MATH77 Chapter 14.1, Section E";
    }
}

//! Tolerance groups of Option 16 for a state of 6 N values: ( 3 g, tolerance ), g = 1 to NEQ / 3; the position
//! tolerance for odd g, the velocity tolerance for even g.
std::vector< std::pair< long, double > > positionVelocityGroups( const long numberOfEquations,
                                                                 const double positionErrorTolerance,
                                                                 const double velocityErrorTolerance )
{
    if( numberOfEquations < 6 || numberOfEquations % 6 != 0 )
    {
        throw std::runtime_error(
                "Error in DIVA integrator: separate position and velocity tolerances need a state of 6 N values (for each "
                "body: 3 position values, then 3 velocity values), but the state has " +
                std::to_string( numberOfEquations ) + " values. Use one absolute tolerance for this state." );
    }
    if( !std::isfinite( positionErrorTolerance ) || !( positionErrorTolerance > 0.0 ) )
    {
        throw std::runtime_error( "Error in DIVA integrator: the position error tolerance is " + toText( positionErrorTolerance ) +
                                  "; it must be finite and larger than 0." );
    }
    if( !std::isfinite( velocityErrorTolerance ) || !( velocityErrorTolerance > 0.0 ) )
    {
        throw std::runtime_error( "Error in DIVA integrator: the velocity error tolerance is " + toText( velocityErrorTolerance ) +
                                  "; it must be finite and larger than 0." );
    }
    std::vector< std::pair< long, double > > groups;
    for( long g = 1; g <= numberOfEquations / 3; g++ )
    {
        groups.push_back( std::make_pair( 3 * g, ( g % 2 == 1 ) ? positionErrorTolerance : velocityErrorTolerance ) );
    }
    return groups;
}

}  // namespace

extern "C" {

//! DIVAF of DIVA: calls the derivative function of the active DivaCore.
static void tudatDivaDerivative( double tspecs[], double y[], double f[], long kord[] )
{
    if( activeCore == nullptr )
    {
        std::fputs( "Error in DIVA integrator: DIVAF call with no active integrator.\n", stderr );
        std::abort( );
    }
    activeCore->divafCallback( tspecs, y, f, kord );
}

//! DIVAO of DIVA: gives the output call to the active DivaCore.
static void tudatDivaOutput( double tspecs[], double y[], double f[], long kord[] )
{
    if( activeCore == nullptr )
    {
        std::fputs( "Error in DIVA integrator: DIVAO call with no active integrator.\n", stderr );
        std::abort( );
    }
    activeCore->divaoCallback( tspecs, y, f, kord );
}
}

namespace tudat
{

namespace numerical_integrators
{

DivaCore::DivaCore( const DerivativeFunction& derivativeFunction,
                    const double initialTime,
                    const double* initialState,
                    const long numberOfEquations,
                    const double initialStepSize,
                    const double absoluteErrorTolerance ):
    DivaCore( derivativeFunction,
              initialTime,
              initialState,
              numberOfEquations,
              initialStepSize,
              std::vector< std::pair< long, double > >( 1, std::make_pair( numberOfEquations, absoluteErrorTolerance ) ) )
{}

DivaCore::DivaCore( const DerivativeFunction& derivativeFunction,
                    const double initialTime,
                    const double* initialState,
                    const long numberOfEquations,
                    const double initialStepSize,
                    const double positionErrorTolerance,
                    const double velocityErrorTolerance ):
    DivaCore( derivativeFunction,
              initialTime,
              initialState,
              numberOfEquations,
              initialStepSize,
              positionVelocityGroups( numberOfEquations, positionErrorTolerance, velocityErrorTolerance ) )
{}

DivaCore::DivaCore( const DerivativeFunction& derivativeFunction,
                    const double initialTime,
                    const double* initialState,
                    const long numberOfEquations,
                    const double initialStepSize,
                    const std::vector< std::pair< long, double > >& errorGroups ):
    derivativeFunction_( derivativeFunction ), numberOfEquations_( numberOfEquations ), initialStepSize_( initialStepSize ),
    errorGroups_( errorGroups ), direction_( 0.0 ), recordedTime_( initialTime ), lastRecordedKstep_( 0 ),
    resumeKord1_( 0 ), numberOfSteps_( 0 ), numberOfDerivativeCalls_( 0 ), stepRecorded_( false ), failed_( false ),
    mode_( notStarted )
{
    if( !derivativeFunction_ )
    {
        throw std::runtime_error( "Error in DIVA integrator: the derivative function is empty." );
    }
    if( numberOfEquations_ < 1 )
    {
        throw std::runtime_error( "Error in DIVA integrator: the state has " + std::to_string( numberOfEquations_ ) +
                                  " values; it must have 1 or more." );
    }
    long lastEquationOfGroup = 0;
    for( const std::pair< long, double >& group: errorGroups_ )
    {
        if( !( group.first > lastEquationOfGroup ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: internal error in the tolerance groups." );
        }
        lastEquationOfGroup = group.first;
    }
    if( errorGroups_.empty( ) || lastEquationOfGroup != numberOfEquations_ )
    {
        throw std::runtime_error( "Error in DIVA integrator: internal error in the tolerance groups." );
    }
    for( const std::pair< long, double >& group: errorGroups_ )
    {
        if( !std::isfinite( group.second ) || !( group.second > 0.0 ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: the absolute error tolerance is " + toText( group.second ) +
                                      "; it must be finite and larger than 0." );
        }
    }
    if( !std::isfinite( initialTime ) || !( std::fabs( initialTime ) < inputBound ) )
    {
        throw std::runtime_error( "Error in DIVA integrator: the initial time is " + toText( initialTime ) +
                                  "; |t0| must be less than 1.0E+100." );
    }
    if( !std::isfinite( initialStepSize_ ) || initialStepSize_ == 0.0 || !( std::fabs( initialStepSize_ ) < inputBound ) )
    {
        throw std::runtime_error( "Error in DIVA integrator: the initial step size is " + toText( initialStepSize_ ) +
                                  "; it must be finite, not zero, and |h0| must be less than 1.0E+100." );
    }
    recordedState_.assign( initialState, initialState + numberOfEquations_ );
    for( long i = 0; i < numberOfEquations_; i++ )
    {
        if( !std::isfinite( recordedState_[ i ] ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: initial state value " + std::to_string( i ) + " is " +
                                      toText( recordedState_[ i ] ) + "; it must be finite." );
        }
    }

    // Dimensions of Section B.1.a and B.1.d, with G tolerance groups: TSPECS 4, Y 2 NEQ, F 21 NEQ + G (G
    // tolerances, then the difference tables with 20 differences), KORD NEQ + 3 + G.
    const long numberOfGroups = static_cast< long >( errorGroups_.size( ) );
    tspecs_.assign( 4, 0.0 );
    y_.assign( 2 * numberOfEquations_, 0.0 );
    f_.assign( 21 * numberOfEquations_ + numberOfGroups, 0.0 );
    kord_.assign( numberOfEquations_ + 3 + numberOfGroups, 0 );

    // Options (Section B.6): -2 nominal values; 1 no initial-point output; 3 with K3 = 1 integrate to TSPECS(4);
    // 6 with K6 = -1 DIVAO at the end of each step; 16 with K16 = NEQ + 4 and M16 = NEQ + 1: group g has its last
    // equation in KORD(NEQ + 3 + g) and its absolute tolerance in F(NEQ + g), g = 1 to G.
    iopt_ = { -2, 1, 3, 1, 6, -1, 16, numberOfEquations_ + 4, numberOfEquations_ + 1, 0 };
}

DivaCore::~DivaCore( )
{
    const DivaCore* expected = this;
    divaToken.compare_exchange_strong( expected, nullptr );
    if( activeCore == this )
    {
        activeCore = nullptr;
    }
}

double DivaCore::nextStepSize( ) const
{
    return ( mode_ == notStarted ) ? initialStepSize_ : tspecs_[ 1 ];
}

void DivaCore::throwIfFailed( ) const
{
    if( failed_ )
    {
        throw std::runtime_error( "Error in DIVA integrator: an earlier DIVA error stopped this integrator. Create a new integrator." );
    }
}

void DivaCore::claimToken( )
{
    const DivaCore* expected = nullptr;
    if( !divaToken.compare_exchange_strong( expected, this ) && expected != this )
    {
        throw std::runtime_error(
                "Error in DIVA integrator: another DIVA integrator is active in this process. DIVA (MATH77) keeps its state in "
                "global C variables, thus only one DIVA integrator can be used at a time. Destroy the other DIVA integrator "
                "first." );
    }
}

void DivaCore::fail( const std::string& message )
{
    failed_ = true;
    throw std::runtime_error( message );
}

void DivaCore::prepareCall( )
{
    callbackException_ = nullptr;
    callbackError_.clear( );
    stepRecorded_ = false;
    activeCore = this;
}

void DivaCore::startDiva( const double stepSize, const double finalOutputPoint )
{
    const long neq = numberOfEquations_;
    direction_ = ( stepSize > 0.0 ) ? 1.0 : -1.0;

    tspecs_[ 0 ] = recordedTime_;
    tspecs_[ 1 ] = stepSize;
    tspecs_[ 2 ] = recordedTime_ + direction_ * farDistance;
    tspecs_[ 3 ] = finalOutputPoint;
    std::fill( y_.begin( ), y_.end( ), 0.0 );
    std::copy( recordedState_.begin( ), recordedState_.end( ), y_.begin( ) );
    std::fill( f_.begin( ), f_.end( ), 0.0 );
    std::fill( kord_.begin( ), kord_.end( ), 0 );
    for( std::size_t g = 0; g < errorGroups_.size( ); g++ )
    {
        f_[ neq + g ] = errorGroups_[ g ].second;
        kord_[ neq + 3 + g ] = errorGroups_[ g ].first;
    }

    // MESS actions (mess.c comment header): MESTOP = 20 with stop level 8, then MERET = 51. Then a DIVA message
    // with a stop level of 8 or less returns to this class and does not stop the program.
    long messActions[ 3 ] = { 20, 8, 51 };
    long messData[ 1 ] = { 0 };
    char messText[ 2 ] = " ";
    ::mess( messActions, messText, 1, messData );

    prepareCall( );
    ::diva( tspecs_.data( ),
            y_.data( ),
            f_.data( ),
            kord_.data( ),
            neq,
            tudatDivaDerivative,
            tudatDivaOutput,
            4L,
            2 * neq,
            static_cast< long >( f_.size( ) ),
            static_cast< long >( kord_.size( ) ),
            iopt_.data( ) );
    activeCore = nullptr;
}

void DivaCore::continueDiva( )
{
    if( kord_[ 0 ] < 0 )
    {
        // After an immediate return (Section B.7), DIVA reads KORD(1) again when it is called (diva.c, labels
        // L_660, L_1840 and L_1870): a negative value gives a new immediate return. Thus put back the value that
        // KORD(1) had before DIVAO changed it.
        if( resumeKord1_ <= 0 )
        {
            fail( "Error in DIVA integrator: no KORD(1) value to continue after an immediate return (value " +
                  std::to_string( resumeKord1_ ) + ")." );
        }
        kord_[ 0 ] = resumeKord1_;
    }
    prepareCall( );
    ::divaa( tspecs_.data( ), y_.data( ), f_.data( ), kord_.data( ), tudatDivaDerivative, tudatDivaOutput );
    activeCore = nullptr;
}

DivaCore::ReturnKind DivaCore::processReturn( )
{
    if( callbackException_ )
    {
        failed_ = true;
        std::exception_ptr exception = callbackException_;
        callbackException_ = nullptr;
        std::rethrow_exception( exception );
    }
    if( !callbackError_.empty( ) )
    {
        fail( callbackError_ );
    }

    const long index = kord_[ 0 ];
    if( index < 0 && stepRecorded_ )
    {
        numberOfSteps_++;
    }
    else if( index == 1 )
    {
        // TSPECS(1) = TSPECS(4) (Section B.5).
        recordedTime_ = tspecs_[ 0 ];
        std::copy( y_.begin( ), y_.begin( ) + numberOfEquations_, recordedState_.begin( ) );
    }
    else if( index == 3 )
    {
        std::fflush( stdout );
        std::cerr << "Warning in DIVA integrator: DIVA message index 3 at t = " << toText( tspecs_[ 0 ] )
                  << ": the step size was reduced so fast that DIVA restarts the integration (MATH77 Chapter 14.1, "
                     "Section E). The text of DIVA is printed above."
                  << std::endl;
        return restartWarning;
    }
    else
    {
        std::fflush( stdout );
        if( index < 0 )
        {
            fail( "Error in DIVA integrator: DIVA returned with KORD(1) = " + std::to_string( index ) + " at t = " +
                  toText( tspecs_[ 0 ] ) + " but recorded no new step." );
        }
        fail( "Error in DIVA integrator: DIVA message index " + std::to_string( index ) + " at t = " + toText( tspecs_[ 0 ] ) + ": " +
              divaMessageText( index ) + ". The text of DIVA is printed above on standard output. This integrator cannot continue." );
    }

    if( !std::isfinite( recordedTime_ ) )
    {
        fail( "Error in DIVA integrator: the time after a step is " + toText( recordedTime_ ) + "." );
    }
    for( long i = 0; i < numberOfEquations_; i++ )
    {
        if( !std::isfinite( recordedState_[ i ] ) )
        {
            fail( "Error in DIVA integrator: state value " + std::to_string( i ) + " is " + toText( recordedState_[ i ] ) +
                  " at t = " + toText( recordedTime_ ) + "." );
        }
    }
    return ( index == 1 ) ? endPointReached : acceptedStep;
}

void DivaCore::takeStep( const double stepSize )
{
    throwIfFailed( );
    if( !std::isfinite( stepSize ) || stepSize == 0.0 )
    {
        throw std::runtime_error( "Error in DIVA integrator: the step size is " + toText( stepSize ) + "; it must be finite and not zero." );
    }

    if( mode_ == notStarted )
    {
        if( !( std::fabs( stepSize ) < inputBound ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: the initial step size is " + toText( stepSize ) +
                                      "; |h0| must be less than 1.0E+100." );
        }
        claimToken( );
        mode_ = stepping;
        const double direction = ( stepSize > 0.0 ) ? 1.0 : -1.0;
        startDiva( stepSize, recordedTime_ + direction * farDistance );
    }
    else
    {
        if( stepSize != nextStepSize( ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: the step size is " + toText( stepSize ) + ", but getNextStepSize( ) is " +
                                      toText( nextStepSize( ) ) +
                                      ". DIVA chooses its own step sizes; v1 accepts only the value of getNextStepSize( )." );
        }
        claimToken( );
        if( mode_ == endReached )
        {
            // Section B.5: a new value of TSPECS(4) continues the integration.
            tspecs_[ 3 ] = recordedTime_ + direction_ * farDistance;
            mode_ = stepping;
        }
        continueDiva( );
    }

    ReturnKind kind = processReturn( );
    while( kind == restartWarning )
    {
        continueDiva( );
        kind = processReturn( );
    }
    if( kind == endPointReached )
    {
        fail( "Error in DIVA integrator: DIVA reached its final output point in the stepping mode at t = " + toText( recordedTime_ ) + "." );
    }
}

void DivaCore::integrateTo( const double tEnd, const double initialStepSize )
{
    throwIfFailed( );
    if( !std::isfinite( tEnd ) || !( std::fabs( tEnd ) < inputBound ) )
    {
        throw std::runtime_error( "Error in DIVA integrator: the end time is " + toText( tEnd ) +
                                  "; it must be finite and |t| must be less than 1.0E+100." );
    }
    if( mode_ == stepping )
    {
        throw std::runtime_error(
                "Error in DIVA integrator: v1: integrateTo is possible on a new integrator or after an earlier integrateTo only." );
    }
    if( tEnd == recordedTime_ )
    {
        return;
    }

    if( mode_ == notStarted )
    {
        if( !std::isfinite( initialStepSize ) || initialStepSize == 0.0 || !( std::fabs( initialStepSize ) < inputBound ) ||
            ( initialStepSize > 0.0 ) != ( tEnd > recordedTime_ ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: the initial step size is " + toText( initialStepSize ) +
                                      "; it must be finite, not zero, |h0| less than 1.0E+100, with the sign of t_end - t0 (t0 = " +
                                      toText( recordedTime_ ) + ", t_end = " + toText( tEnd ) + ")." );
        }
        claimToken( );
        mode_ = endReached;
        startDiva( initialStepSize, tEnd );
    }
    else
    {
        if( !( ( tEnd - recordedTime_ ) * direction_ > 0.0 ) )
        {
            throw std::runtime_error( "Error in DIVA integrator: the end time " + toText( tEnd ) + " is not beyond the current time " +
                                      toText( recordedTime_ ) + " in the direction of the integration." );
        }
        claimToken( );
        tspecs_[ 3 ] = tEnd;
        continueDiva( );
    }

    while( processReturn( ) != endPointReached )
    {
        continueDiva( );
    }

    std::uint64_t endBits = 0;
    std::uint64_t timeBits = 0;
    std::memcpy( &endBits, &tEnd, sizeof( endBits ) );
    std::memcpy( &timeBits, &recordedTime_, sizeof( timeBits ) );
    if( endBits != timeBits )
    {
        fail( "Error in DIVA integrator: DIVA ended at t = " + toText( recordedTime_ ) + ", not at the requested end time " + toText( tEnd ) +
              " (the bits differ)." );
    }
}

void DivaCore::divafCallback( double tspecs[], double y[], double f[], long kord[] )
{
    numberOfDerivativeCalls_++;
    try
    {
        derivativeFunction_( tspecs[ 0 ], y, f );
    }
    catch( ... )
    {
        // An exception must not pass through the C frames of DIVA. Keep it and ask DIVA for an immediate
        // return (Section B.7).
        callbackException_ = std::current_exception( );
        kord[ 0 ] = -1;
    }
}

void DivaCore::divaoCallback( double tspecs[], double y[], double f[], long kord[] )
{
    TUDAT_UNUSED_PARAMETER( f );
    // An exception must not pass through the C frames of DIVA (for example a failed allocation of the error text).
    try
    {
        const long index = kord[ 0 ];
        if( index == 6 )
        {
            // End of a step (Option 6). Record the step if KSTEP (Section B.7.c) increased.
            long id[ 5 ] = { 0, 0, 0, 0, 0 };
            double rd[ 3 ] = { 0.0, 0.0, 0.0 };
            ::divaco( id, rd );
            if( id[ 1 ] > lastRecordedKstep_ )
            {
                lastRecordedKstep_ = id[ 1 ];
                recordedTime_ = tspecs[ 0 ];
                std::copy( y, y + numberOfEquations_, recordedState_.begin( ) );
                stepRecorded_ = true;
                resumeKord1_ = index;
                kord[ 0 ] = -1;
            }
        }
        else if( index != 3 && index != 4 )
        {
            callbackError_ = "Error in DIVA integrator: unexpected DIVAO call with KORD(1) = " + std::to_string( index ) + " at t = " +
                             toText( tspecs[ 0 ] ) + ".";
            kord[ 0 ] = -1;
        }
    }
    catch( ... )
    {
        callbackException_ = std::current_exception( );
        kord[ 0 ] = -1;
    }
}

}  // namespace numerical_integrators

}  // namespace tudat
