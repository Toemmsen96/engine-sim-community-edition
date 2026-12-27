#ifndef ATG_ENGINE_SIM_WANKEL_PERIPHERAL_PORT_NODE_H
#define ATG_ENGINE_SIM_WANKEL_PERIPHERAL_PORT_NODE_H

#include "object_reference_node.h"

#include "function_node.h"

#include "engine_sim.h"

namespace es_script {

    class WankelPeripheralPortNode : public ObjectReferenceNode<WankelPeripheralPortNode> {
    public:
        WankelPeripheralPortNode() { /* void */ }
        virtual ~WankelPeripheralPortNode() { /* void */ }

        virtual void generate(WankelPeripheralPort *port, GasSystem *runner, EngineContext *context) const {
            WankelPeripheralPort::Parameters params;
            params.startAngle = m_startAngle;
            params.endAngle = m_endAngle;
            params.flowRate = m_flowRate->generate(context);
            params.runner = runner;

            port->initialize(params);
        }

    protected:
        virtual void registerInputs() {
            addInput("start_angle", &m_startAngle);
            addInput("end_angle", &m_endAngle);
            addInput("flow_rate", &m_flowRate, InputTarget::Type::Object);

            ObjectReferenceNode<WankelPeripheralPortNode>::registerInputs();
        }

        virtual void _evaluate() {
            setOutput(this);

            // Read inputs
            readAllInputs();
        }

        double m_startAngle = 0.0;
        double m_endAngle = 0.0;
        FunctionNode *m_flowRate = nullptr;
    };

    // An opening in a side plate instead.
    class WankelSidePortNode : public WankelPeripheralPortNode {
    public:
        virtual void generate(WankelPeripheralPort *port, GasSystem *runner, EngineContext *) const override {
            WankelPeripheralPort::Parameters params;
            params.runner = runner;
            params.side = true;
            params.opens = m_opens;
            params.closes = m_closes;
            params.ramp = m_ramp;
            params.sideFlowRate = m_maxFlowRate;

            port->initialize(params);
        }

    protected:
        virtual void registerInputs() override {
            addInput("opens_after_tdc", &m_opens);
            addInput("closes_after_bdc", &m_closes);
            addInput("ramp", &m_ramp);
            addInput("max_flow_rate", &m_maxFlowRate);

            ObjectReferenceNode<WankelPeripheralPortNode>::registerInputs();
        }

        double m_opens = 0.0;
        double m_closes = 0.0;
        double m_ramp = 0.0;
        double m_maxFlowRate = 0.0;
    };

} /* namespace es_script */

#endif /* ATG_ENGINE_SIM_WANKEL_PERIPHERAL_PORT_NODE_H */
