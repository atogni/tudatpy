/*    Copyright (c) 2010-2026, Delft University of Technology
 *    All rigths reserved
 *
 *    This file is part of the Tudat. Redistribution and use in source and
 *    binary forms, with or without modification, are permitted exclusively
 *    under the terms of the Modified BSD license. You should have received
 *    a copy of the license with this file. If not, please or visit:
 *    http://tudat.tudelft.nl/LICENSE.
 *
 *    DIVA integrator: the variable-order Adams integrator DIVA of MATH77 (F. T. Krogh, JPL) as a Tudat
 *    numerical integrator.
 *
 *    Source of DIVA: netlib mathc90.tgz (SHA-256 52c157d717ddb2bd0d824f300f962b5cab8ad29e97a2423f385f5681187622e4),
 *    in third_parties/diva. The Caltech notice and licence of these files are in third_parties/diva/license; the
 *    notice file is third_parties/diva/README.md.
 *
 *    References
 *      Krogh, F. T. (1974). Changing stepsize in the integration of differential equations using modified divided
 *          differences. In D. G. Bettis (ed.), Proceedings of the Conference on the Numerical Solution of Ordinary
 *          Differential Equations, Lecture Notes in Mathematics 362, pp. 22-71, Springer, Berlin.
 *          DOI 10.1007/BFb0066584.
 *      Krogh, F. T. MATH77 Chapter 14.1, Variable Order Adams Method for Ordinary Differential Equations,
 *          July 11, 2015 (https://netlib.org/math/docpdf/ch14-01.pdf).
 *
 *    Limits of version 1:
 *      1. Double time, double time step and an Eigen state of double only. Other types give a compile-time error
 *         in this class and a run-time error in createIntegrator.
 *      2. First-order equations only (no Option 17 of DIVA).
 *      3. DIVA keeps its state in global C variables. Thus one DIVA integrator can be active in a process at a
 *         time; a second one throws at its first step. DIVA is not safe for threads. This check cannot see code
 *         that calls the C functions of DIVA directly.
 *      4. Absolute local error tolerances only (Option 16). Either one tolerance for all components, or one
 *         tolerance for the position values and one for the velocity values of a state of 6 N values (for each
 *         body: 3 position values, then 3 velocity values). The rule is by index: the integrator does not know the
 *         meaning of a value. The relative error test of DIVA is relative to the change of the solution in one
 *         step, not to the solution; it is not used. No minimum or maximum step size and no order options.
 *      5. DIVA selects its own step sizes: after the first step, performIntegrationStep accepts only the value
 *         of getNextStepSize( ). getNextStepSize( ) gives TSPECS(2) after the step, that is the step just taken;
 *         the next step of DIVA can be different. The Tudat controller gives this value back, and the wrapper
 *         accepts only this value.
 *      6. No rollback (throws), no change of the state (throws unless the new state is equal to the current
 *         state), no evaluation of termination conditions on minor steps.
 *      7. integrateTo gives the end time to the last bit. It is possible on a new integrator or after an earlier
 *         integrateTo, not after performIntegrationStep.
 *      8. DIVA prints its messages to standard output. DIVA message index 3 gives a printed warning and the
 *         integration continues. Each other index gives std::runtime_error; after an error the integrator cannot
 *         continue. Each start sets the stop level of the DIVA message routine MESS to 8 (process-wide).
 *         The time in the warning and error texts of this wrapper is TSPECS(1). This can be a trial point of
 *         DIVA, not TN of the last accepted step.
 *      9. Lower limit of the tolerance. If the absolute tolerance is too small for the round-off of the largest
 *         state component, DIVA gives message index 2 ("Error tolerance too small") and the wrapper throws. In a
 *         Tudat propagation the controller catches the exception and gives a shorter arc: check
 *         integrationCompletedSuccessfully( ). The limit is not sharp, and a run can stop late in the arc.
 *         Measured examples: Kepler orbit in units a = 1, mu = 1: about 1E-13. 5-year propagations in SI units
 *         (maximum position error against a reference): with one tolerance, Moon (geocentric) smallest tolerance
 *         that completed 5E-4 m (error 0.52 m), Mars barycentre (heliocentric) 0.05 m (error 43 m; 0.1 m to
 *         0.3 m did not complete). With a position and a velocity tolerance: Moon best error 0.13 m (2E-3 m and
 *         5E-9 m/s), Mars best error 0.050 m (0.05 m and 5E-10 m/s); the smallest velocity tolerances that
 *         completed were 4.2E-9 m/s (Moon) and 5E-10 m/s (Mars). No tolerance gave 0.03 m or less. The cause of
 *         the limit is the noise test of DIVA (message index 2), for each tolerance group. With the ratio
 *         m = ( position tolerance / velocity tolerance ) x n (n the mean motion): for m <= 0.01 all failed runs
 *         stopped on a position equation, for m >= 3 all stopped on a velocity equation, and for m from 0.1 to 1
 *         they stopped on equations of the two kinds (Moon, m = 1: velocity equations only).
 */

#ifndef TUDAT_DIVA_INTEGRATOR_H
#define TUDAT_DIVA_INTEGRATOR_H

#include <exception>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "tudat/math/integrators/numericalIntegrator.h"

namespace tudat
{

namespace numerical_integrators
{

//! Trait that is true for the types that the DIVA integrator (version 1) supports.
/*!
 *  True for double time, double time step and an Eigen matrix or vector of double (all sizes and storage orders).
 */
template< typename IndependentVariableType, typename StateType, typename TimeStepType >
struct IsDivaSupportedType : std::false_type {
};

template< int Rows, int Cols, int Options, int MaxRows, int MaxCols >
struct IsDivaSupportedType< double, Eigen::Matrix< double, Rows, Cols, Options, MaxRows, MaxCols >, double > : std::true_type {
};

//! Calls of the C functions of DIVA for one problem (not a template).
/*!
 *  The class holds the arrays of DIVA, the derivative function and the last accepted step. It calls diva, divaa
 *  and divaco. One accepted DIVA step is one step of this class. Only one DivaCore can call DIVA in a process at
 *  a time (see the limits in the header comment).
 */
class DivaCore
{
public:
    //! Derivative function: f = dy/dt at time t, with numberOfEquations values each in y and f.
    typedef std::function< void( const double t, const double* y, double* f ) > DerivativeFunction;

    //! Constructor.
    /*!
     *  \param derivativeFunction Derivative function.
     *  \param initialTime Initial time; |initialTime| must be less than 1.0E+100.
     *  \param initialState Pointer to numberOfEquations initial values (finite).
     *  \param numberOfEquations Number of first-order equations (larger than 0).
     *  \param initialStepSize Initial step size (finite, not zero, |h| less than 1.0E+100).
     *  \param absoluteErrorTolerance Absolute local error tolerance per step (finite, larger than 0).
     */
    DivaCore( const DerivativeFunction& derivativeFunction,
              const double initialTime,
              const double* initialState,
              const long numberOfEquations,
              const double initialStepSize,
              const double absoluteErrorTolerance );

    //! Constructor with one absolute tolerance for the position values and one for the velocity values.
    /*!
     *  The state must have 6 N values (N >= 1). In each block of 6 values, the values 1 to 3 get the position
     *  tolerance and the values 4 to 6 get the velocity tolerance (Option 16 with NEQ / 3 groups). The rule is by
     *  index: the integrator does not know the meaning of a value.
     *  \param derivativeFunction Derivative function.
     *  \param initialTime Initial time; |initialTime| must be less than 1.0E+100.
     *  \param initialState Pointer to numberOfEquations initial values (finite).
     *  \param numberOfEquations Number of first-order equations (6 N, N >= 1; else this constructor throws).
     *  \param initialStepSize Initial step size (finite, not zero, |h| less than 1.0E+100).
     *  \param positionErrorTolerance Absolute local error tolerance per step of the position values (finite,
     *      larger than 0).
     *  \param velocityErrorTolerance Absolute local error tolerance per step of the velocity values (finite,
     *      larger than 0).
     */
    DivaCore( const DerivativeFunction& derivativeFunction,
              const double initialTime,
              const double* initialState,
              const long numberOfEquations,
              const double initialStepSize,
              const double positionErrorTolerance,
              const double velocityErrorTolerance );

    //! Destructor. Releases the DIVA token if this object holds it.
    ~DivaCore( );

    DivaCore( const DivaCore& ) = delete;
    DivaCore& operator=( const DivaCore& ) = delete;

    //! Take one accepted DIVA step (stepping mode).
    /*!
     *  \param stepSize For the first step: the initial step size (its sign gives the direction). For each later
     *      step: must be equal to nextStepSize( ).
     */
    void takeStep( const double stepSize );

    //! Integrate to tEnd exactly (integrateTo mode).
    /*!
     *  \param tEnd End time.
     *  \param initialStepSize Initial step size if DIVA has not started; its sign must be the sign of
     *      tEnd - current time.
     */
    void integrateTo( const double tEnd, const double initialStepSize );

    //! Time of the last accepted step (the initial time before the first step).
    double currentTime( ) const
    {
        return recordedTime_;
    }

    //! Pointer to the numberOfEquations values of the state at currentTime( ).
    const double* currentState( ) const
    {
        return recordedState_.data( );
    }

    //! The initial step size before the first step, else TSPECS(2) of DIVA after the step (the step just taken).
    double nextStepSize( ) const;

    //! Number of equations.
    long numberOfEquations( ) const
    {
        return numberOfEquations_;
    }

    //! Number of accepted steps (returns of DIVA with KORD(1) < 0 after a recorded step).
    long numberOfSteps( ) const
    {
        return numberOfSteps_;
    }

    //! Number of calls of the derivative function by DIVA.
    long numberOfDerivativeCalls( ) const
    {
        return numberOfDerivativeCalls_;
    }

    //! For the C call-back of DIVA only (DIVAF). Do not call.
    void divafCallback( double tspecs[], double y[], double f[], long kord[] );

    //! For the C call-back of DIVA only (DIVAO). Do not call.
    void divaoCallback( double tspecs[], double y[], double f[], long kord[] );

private:
    //! Constructor that the two public constructors call.
    /*!
     *  \param errorGroups For each tolerance group of Option 16: the index of its last equation (counted from 1)
     *      and its absolute tolerance. The indices increase and the last one is numberOfEquations.
     */
    DivaCore( const DerivativeFunction& derivativeFunction,
              const double initialTime,
              const double* initialState,
              const long numberOfEquations,
              const double initialStepSize,
              const std::vector< std::pair< long, double > >& errorGroups );

    enum DivaMode { notStarted, stepping, endReached };

    enum ReturnKind { acceptedStep, endPointReached, restartWarning };

    void throwIfFailed( ) const;

    void claimToken( );

    void prepareCall( );

    void startDiva( const double stepSize, const double finalOutputPoint );

    void continueDiva( );

    ReturnKind processReturn( );

    [[noreturn]] void fail( const std::string& message );

    DerivativeFunction derivativeFunction_;

    long numberOfEquations_;

    double initialStepSize_;

    std::vector< std::pair< long, double > > errorGroups_;

    double direction_;

    std::vector< double > tspecs_;

    std::vector< double > y_;

    std::vector< double > f_;

    std::vector< long > kord_;

    std::vector< long > iopt_;

    double recordedTime_;

    std::vector< double > recordedState_;

    long lastRecordedKstep_;

    long resumeKord1_;

    long numberOfSteps_;

    long numberOfDerivativeCalls_;

    bool stepRecorded_;

    std::exception_ptr callbackException_;

    std::string callbackError_;

    bool failed_;

    DivaMode mode_;
};

//! DIVA (MATH77) as a Tudat numerical integrator.
/*!
 *  See the header comment of this file for the method, the references and the limits of version 1.
 */
template< typename IndependentVariableType = double,
          typename StateType = Eigen::VectorXd,
          typename StateDerivativeType = StateType,
          typename TimeStepType = IndependentVariableType >
class DivaIntegrator : public NumericalIntegrator< IndependentVariableType, StateType, StateDerivativeType, TimeStepType >
{
    static_assert( IsDivaSupportedType< IndependentVariableType, StateType, TimeStepType >::value &&
                           std::is_same< StateDerivativeType, StateType >::value,
                   "DIVA integrator (v1) supports only double time, double time step and an Eigen state of double." );

public:
    typedef NumericalIntegrator< IndependentVariableType, StateType, StateDerivativeType, TimeStepType > Base;

    typedef typename Base::StateDerivativeFunction StateDerivativeFunction;

    //! Constructor.
    /*!
     *  \param stateDerivativeFunction State derivative function.
     *  \param intervalStart Initial time.
     *  \param initialState Initial state.
     *  \param initialStepSize Initial step size (its sign gives the direction of the stepping mode).
     *  \param absoluteErrorTolerance Absolute local error tolerance per step, the same for all components.
     */
    DivaIntegrator( const StateDerivativeFunction& stateDerivativeFunction,
                    const IndependentVariableType intervalStart,
                    const StateType& initialState,
                    const TimeStepType initialStepSize,
                    const double absoluteErrorTolerance ):
        Base( stateDerivativeFunction ), rows_( initialState.rows( ) ), cols_( initialState.cols( ) ),
        core_( [ this ]( const double t, const double* y, double* f ) { evaluateDerivative( t, y, f ); },
               intervalStart,
               initialState.data( ),
               static_cast< long >( initialState.rows( ) * initialState.cols( ) ),
               initialStepSize,
               absoluteErrorTolerance )
    {}

    //! Constructor with one absolute tolerance for the position values and one for the velocity values.
    /*!
     *  The state must have 6 N values (N >= 1): in each block of 6 values, the values 1 to 3 get the position
     *  tolerance and the values 4 to 6 get the velocity tolerance. The rule is by index in the storage order of
     *  the Eigen state (column by column for the default column-major matrix, row by row for a row-major matrix):
     *  the integrator does not know the meaning of a value. Throws if the state does not have 6 N values.
     *  \param stateDerivativeFunction State derivative function.
     *  \param intervalStart Initial time.
     *  \param initialState Initial state.
     *  \param initialStepSize Initial step size (its sign gives the direction of the stepping mode).
     *  \param positionErrorTolerance Absolute local error tolerance per step of the position values.
     *  \param velocityErrorTolerance Absolute local error tolerance per step of the velocity values.
     */
    DivaIntegrator( const StateDerivativeFunction& stateDerivativeFunction,
                    const IndependentVariableType intervalStart,
                    const StateType& initialState,
                    const TimeStepType initialStepSize,
                    const double positionErrorTolerance,
                    const double velocityErrorTolerance ):
        Base( stateDerivativeFunction ), rows_( initialState.rows( ) ), cols_( initialState.cols( ) ),
        core_( [ this ]( const double t, const double* y, double* f ) { evaluateDerivative( t, y, f ); },
               intervalStart,
               initialState.data( ),
               static_cast< long >( initialState.rows( ) * initialState.cols( ) ),
               initialStepSize,
               positionErrorTolerance,
               velocityErrorTolerance )
    {}

    ~DivaIntegrator( ) {}

    //! TSPECS(2) of DIVA after the step: the step just taken, not the next step of DIVA (see limit 5).
    TimeStepType getNextStepSize( ) const override
    {
        return core_.nextStepSize( );
    }

    //! State at the last accepted step.
    StateType getCurrentState( ) const override
    {
        return StateType( Eigen::Map< const StateType >( core_.currentState( ), rows_, cols_ ) );
    }

    //! Time of the last accepted step.
    IndependentVariableType getCurrentIndependentVariable( ) const override
    {
        return core_.currentTime( );
    }

    //! Not possible with DIVA: throws.
    bool rollbackToPreviousState( ) override
    {
        throw std::runtime_error(
                "DIVA integrator (v1) cannot roll back a step. Do not use exact termination conditions with DIVA." );
    }

    //! Take one accepted DIVA step.
    /*!
     *  \param stepSize For the first step: the initial step size. For each later step: must be equal to
     *      getNextStepSize( ).
     *  \return State at the end of the step.
     */
    StateType performIntegrationStep( const TimeStepType stepSize ) override
    {
        core_.takeStep( stepSize );
        return getCurrentState( );
    }

    //! Integrate to intervalEnd; the end time is exact to the last bit.
    /*!
     *  \param intervalEnd End time.
     *  \param initialStepSize Initial step size (used only if DIVA has not started).
     *  \param finalTimeTolerance Not used (the end time is exact).
     *  \return State at intervalEnd.
     */
    StateType integrateTo( const IndependentVariableType intervalEnd,
                           const TimeStepType initialStepSize,
                           const TimeStepType finalTimeTolerance = std::numeric_limits< TimeStepType >::epsilon( ) ) override
    {
        TUDAT_UNUSED_PARAMETER( finalTimeTolerance );
        core_.integrateTo( intervalEnd, initialStepSize );
        return getCurrentState( );
    }

    //! Accepts only a state that is equal to the current state (then it does nothing); else throws.
    void modifyCurrentState( const StateType& newState, const bool allowRollback = false ) override
    {
        TUDAT_UNUSED_PARAMETER( allowRollback );
        const StateType currentState = getCurrentState( );
        if( newState.rows( ) != currentState.rows( ) || newState.cols( ) != currentState.cols( ) ||
            !( newState.array( ) == currentState.array( ) ).all( ) )
        {
            throw std::runtime_error( "DIVA integrator (v1) cannot change the state during the integration." );
        }
    }

    //! Number of accepted steps.
    long getNumberOfSteps( ) const
    {
        return core_.numberOfSteps( );
    }

    //! Number of calls of the state derivative function by DIVA.
    long getNumberOfDerivativeCalls( ) const
    {
        return core_.numberOfDerivativeCalls( );
    }

private:
    void evaluateDerivative( const double t, const double* y, double* f )
    {
        const StateType state = Eigen::Map< const StateType >( y, rows_, cols_ );
        const StateDerivativeType derivative = this->stateDerivativeFunction_( t, state );
        if( derivative.rows( ) != rows_ || derivative.cols( ) != cols_ )
        {
            throw std::runtime_error( "Error in DIVA integrator: the state derivative has " + std::to_string( derivative.rows( ) ) +
                                      " x " + std::to_string( derivative.cols( ) ) + " values, but the state has " +
                                      std::to_string( rows_ ) + " x " + std::to_string( cols_ ) + "." );
        }
        Eigen::Map< StateType >( f, rows_, cols_ ) = derivative;
    }

    const Eigen::Index rows_;

    const Eigen::Index cols_;

    DivaCore core_;
};

}  // namespace numerical_integrators

}  // namespace tudat

#endif  // TUDAT_DIVA_INTEGRATOR_H
