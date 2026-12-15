/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.alg.layered.issues;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;

import org.eclipse.elk.alg.layered.components.ComponentOrderingStrategy;
import org.eclipse.elk.alg.layered.components.ComponentsProcessor;
import org.eclipse.elk.alg.layered.graph.LEdge;
import org.eclipse.elk.alg.layered.graph.LGraph;
import org.eclipse.elk.alg.layered.graph.LLabel;
import org.eclipse.elk.alg.layered.graph.LNode;
import org.eclipse.elk.alg.layered.graph.LNode.NodeType;
import org.eclipse.elk.alg.layered.graph.LPort;
import org.eclipse.elk.alg.layered.options.GraphProperties;
import org.eclipse.elk.alg.layered.options.InternalProperties;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.math.KVectorChain;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.Direction;
import org.eclipse.elk.core.options.EdgeRouting;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/** Regression tests for connected-component compaction with fractional dimensions. */
public class Issue1249Test {

    private static final double[][][] EQUAL_CENTERS = {
        {{10, 10}}, {{20.94, 20}, {20, 10}}, {{70, 20}}, {{10, 10}},
    };

    private static final double[][][] CYCLIC_CONSTRAINTS = {
        {{14.38317706861866, 54.03191976269657}, {25.49624675255781, 11.49588730392098}},
        {{62.276245962161184, 15.19235994325777}},
        {{39.00503476284017, 49.710960669660196}, {52.28092115184189, 34.05959462766045},
            {20.233308501364352, 40.747006012818765}},
        {{40.64614702791641, 25.012238268772002}, {49.19205940114004, 49.17566884855343},
            {35.7475344141001, 41.08419263966738}},
    };

    @BeforeClass
    public static void initializeLayout() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /**
     * The fractional dimensions make two compaction hitboxes share a scanline center.
     * Each row below is a disconnected component before layout.
     *
     * <pre>
     * [a]
     * [b] --> [c]
     * [d]
     * [e]
     * </pre>
     */
    @Test
    public void layoutsWithEqualScanlineCentersAreFiniteAndDisjoint() {
        assertFiniteAndDisjointLayout(EQUAL_CENTERS);
    }

    /**
     * These four components produce a cycle in the constraints for compaction.
     * Each row below is a disconnected component before layout.
     *
     * <pre>
     * [a] --> [b]
     * [c]
     * [d] --> [e] --> [f]
     * [g] --> [h] --> [i]
     * </pre>
     */
    @Test
    public void fractionalComponentsWithCyclicConstraintsAreFiniteAndDisjoint() {
        assertFiniteAndDisjointLayout(CYCLIC_CONSTRAINTS);
    }

    /**
     * Compare the fallback on a constraint cycle to placement with compaction disabled.
     * The staggered nodes constrain A to B's left at the top and B to A's left at the bottom.
     * The external-port-only component E exercises cleanup of temporary geometry.
     *
     * <pre>
     *         x=10        x=70
     * y=10    [A top]     [B top]
     * y=70    [B bottom]  [A bottom]
     * y=100   E at x=-20
     * </pre>
     */
    @Test
    public void groupedPlacersPreserveOffsetsAndRemoveTemporaryGeometry() {
        for (ComponentOrderingStrategy order : List.of(ComponentOrderingStrategy.NONE,
                ComponentOrderingStrategy.GROUP_MODEL_ORDER)) {
            assertEquals(order.toString(), combineGroups(order, false), combineGroups(order, true));
        }
    }

    private List<KVector> combineGroups(final ComponentOrderingStrategy order, final boolean compact) {
        LGraph a = new LGraph();
        LGraph b = new LGraph();
        LGraph external = new LGraph();
        for (LGraph component : List.of(a, b, external)) {
            component.getSize().set(10, 10);
        }
        a.setProperty(CoreOptions.DIRECTION, Direction.RIGHT);
        a.setProperty(LayeredOptions.EDGE_ROUTING, EdgeRouting.ORTHOGONAL);
        a.setProperty(LayeredOptions.SPACING_COMPONENT_COMPONENT, 20.0);
        a.setProperty(LayeredOptions.COMPACTION_CONNECTED_COMPONENTS, compact);
        a.getOffset().set(17, 23);
        b.getOffset().set(29, 31);
        external.getOffset().set(37, 41);

        // These staggered groups impose opposite horizontal constraints once placed.
        LNode aTop = placedNode(a, 10, 10);
        placedNode(a, 70, 70);
        placedNode(b, 70, 10);
        placedNode(b, 10, 70);
        LPort edgePort = new LPort();
        edgePort.setNode(aTop);
        LEdge edge = new LEdge();
        edge.setSource(edgePort);
        edge.setTarget(edgePort);
        edge.getBendPoints().add(aTop.getPosition().clone().add(1, 2));
        KVectorChain junctions = new KVectorChain();
        junctions.add(aTop.getPosition().clone().add(2, 3));
        edge.setProperty(LayeredOptions.JUNCTION_POINTS, junctions);
        LLabel label = new LLabel();
        label.getPosition().set(aTop.getPosition()).add(3, 4);
        edge.getLabels().add(label);

        LNode externalNode = placedNode(external, -20, 100);
        externalNode.setType(NodeType.EXTERNAL_PORT);
        externalNode.setProperty(InternalProperties.EXT_PORT_SIDE, PortSide.WEST);
        external.setProperty(InternalProperties.EXT_PORT_CONNECTIONS, EnumSet.of(PortSide.WEST));
        LPort externalPort = new LPort();
        externalPort.setNode(externalNode);
        externalPort.setSide(PortSide.EAST);

        LGraph target = new LGraph();
        target.setProperty(InternalProperties.GRAPH_PROPERTIES, EnumSet.of(GraphProperties.EXTERNAL_PORTS));
        target.setProperty(LayeredOptions.CONSIDER_MODEL_ORDER_COMPONENTS, order);
        ComponentsProcessor processor = new ComponentsProcessor();
        processor.split(target);
        processor.combine(List.of(a, b, external), target);

        // Only the original nodes and edges should remain after the fallback.
        assertEquals(5, target.getLayerlessNodes().size());
        assertTrue(externalPort.getOutgoingEdges().isEmpty());
        assertTrue(externalPort.getIncomingEdges().isEmpty());
        assertEquals(List.of(edge), edgePort.getOutgoingEdges());
        assertEquals(List.of(edge), edgePort.getIncomingEdges());
        List<KVector> geometry = new ArrayList<>(List.of(target.getSize(), label.getPosition()));
        geometry.addAll(edge.getBendPoints());
        geometry.addAll(junctions);
        target.getLayerlessNodes().forEach(node -> geometry.add(node.getPosition()));
        return geometry;
    }

    /**
     * Creates a node in component-local coordinates so the placer's offset puts it at the given diagram position.
     */
    private LNode placedNode(final LGraph graph, final double x, final double y) {
        LNode node = new LNode(graph);
        node.getPosition().set(x - graph.getOffset().x, y - graph.getOffset().y);
        node.getSize().set(10, 10);
        graph.getLayerlessNodes().add(node);
        return node;
    }

    private void assertFiniteAndDisjointLayout(final double[][][] dimensions) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, "org.eclipse.elk.layered");
        graph.setProperty(LayeredOptions.COMPACTION_CONNECTED_COMPONENTS, true);

        List<List<ElkNode>> components = new ArrayList<>();
        for (double[][] componentDimensions : dimensions) {
            List<ElkNode> component = new ArrayList<>();
            for (double[] size : componentDimensions) {
                ElkNode node = ElkGraphUtil.createNode(graph);
                node.setDimensions(size[0], size[1]);
                if (!component.isEmpty()) {
                    ElkGraphUtil.createSimpleEdge(component.get(component.size() - 1), node);
                }
                component.add(node);
            }
            components.add(component);
        }

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        for (int i = 0; i < components.size(); i++) {
            for (int j = i + 1; j < components.size(); j++) {
                for (ElkNode a : components.get(i)) {
                    for (ElkNode b : components.get(j)) {
                        assertFalse("Nodes from different components overlap", overlaps(a, b));
                    }
                }
            }
        }

        List<Double> geometry = new ArrayList<>(List.of(graph.getWidth(), graph.getHeight()));
        for (ElkNode node : graph.getChildren()) {
            geometry.addAll(List.of(node.getX(), node.getY(), node.getWidth(), node.getHeight()));
        }
        for (ElkEdge edge : graph.getContainedEdges()) {
            assertFalse("Expected a routed edge", edge.getSections().isEmpty());
            for (ElkEdgeSection section : edge.getSections()) {
                geometry.addAll(List.of(section.getStartX(), section.getStartY(), section.getEndX(), section.getEndY()));
                section.getBendPoints().forEach(bend -> geometry.addAll(List.of(bend.getX(), bend.getY())));
            }
        }
        assertTrue("Expected all layout coordinates to be finite", geometry.stream().allMatch(Double::isFinite));
    }

    private boolean overlaps(final ElkNode a, final ElkNode b) {
        return a.getX() < b.getX() + b.getWidth() && b.getX() < a.getX() + a.getWidth()
                && a.getY() < b.getY() + b.getHeight() && b.getY() < a.getY() + a.getHeight();
    }
}
