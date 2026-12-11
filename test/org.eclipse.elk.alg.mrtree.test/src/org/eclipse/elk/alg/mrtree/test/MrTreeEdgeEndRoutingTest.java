/*******************************************************************************
 * Copyright (c) 2026 Obeo and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * SPDX-License-Identifier: EPL-2.0
 *******************************************************************************/
package org.eclipse.elk.alg.mrtree.test;

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;

import org.eclipse.elk.alg.mrtree.options.EdgeRoutingMode;
import org.eclipse.elk.alg.mrtree.options.MrTreeMetaDataProvider;
import org.eclipse.elk.alg.mrtree.options.MrTreeOptions;
import org.eclipse.elk.alg.mrtree.options.OrderWeighting;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.Direction;
import org.eclipse.elk.core.util.BasicProgressMonitor;
import org.eclipse.elk.graph.ElkBendPoint;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** Tests edge approaches independently of node placement in all four layout directions. */
@RunWith(Parameterized.class)
public class MrTreeEdgeEndRoutingTest {
    private static final double EPSILON = 0.0001d;
    private final Direction direction;
    private final double flowX;
    private final double flowY;

    @Parameters(name = "{0}")
    public static Collection<Object[]> directions() {
        return Arrays.asList(new Object[][] {
            {Direction.DOWN, 0d, 1d}, {Direction.UP, 0d, -1d},
            {Direction.RIGHT, 1d, 0d}, {Direction.LEFT, -1d, 0d}
        });
    }

    public MrTreeEdgeEndRoutingTest(final Direction direction, final double flowX, final double flowY) {
        this.direction = direction;
        this.flowX = flowX;
        this.flowY = flowY;
    }

    @BeforeClass
    public static void initializeLayout() {
        LayoutMetaDataService.getInstance().registerLayoutMetaDataProviders(
                new CoreOptions(), new MrTreeMetaDataProvider());
    }

    @Test
    public void edgeEndsFollowLayoutDirection() {
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        layout(graph);
        for (ElkEdge edge : graph.getContainedEdges()) {
            List<KVector> route = points(edge);
            assertSegment(route.get(0), route.get(1), 20);
            assertSegment(route.get(route.size() - 2), route.get(route.size() - 1), 20);
        }
    }

    @Test
    public void approachDoesNotChangePlacementOrAnchors() {
        ElkNode control = createTree(60, 0, EdgeRoutingMode.AVOID_OVERLAP, true);
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        layout(control);
        layout(graph);
        assertPlacementEquals(control, graph);
        for (int i = 0; i < graph.getContainedEdges().size(); i++) {
            List<KVector> before = points(control.getContainedEdges().get(i));
            List<KVector> after = points(graph.getContainedEdges().get(i));
            assertPointEquals(before.get(0), after.get(0));
            assertPointEquals(before.get(before.size() - 1), after.get(after.size() - 1));
        }
    }

    @Test
    public void approachIsShortenedWhenSpaceIsInsufficient() {
        ElkNode graph = createTree(30, 20, EdgeRoutingMode.AVOID_OVERLAP, false);
        ElkNode control = createTree(30, 0, EdgeRoutingMode.AVOID_OVERLAP, false);
        layout(graph);
        layout(control);
        assertPlacementEquals(control, graph);
        for (ElkEdge edge : graph.getContainedEdges()) {
            List<KVector> route = points(edge);
            assertSegment(route.get(0), route.get(1), 20);
            assertSegment(route.get(route.size() - 2), route.get(route.size() - 1), 10);
        }
    }

    @Test
    public void repeatedLayoutsKeepPlacementAndRoutes() {
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        ElkNode reference = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        layout(reference);
        for (int iteration = 0; iteration < 5; iteration++) {
            layout(graph);
            assertPlacementEquals(reference, graph);
            assertRoutesEqual(reference, graph);
        }
    }

    @Test
    public void middleToMiddleIgnoresApproachLength() {
        ElkNode control = createTree(60, 0, EdgeRoutingMode.MIDDLE_TO_MIDDLE, true);
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.MIDDLE_TO_MIDDLE, true);
        layout(control);
        layout(graph);
        assertPlacementEquals(control, graph);
        assertRoutesEqual(control, graph);
    }

    private ElkNode createTree(final double nodeGap, final double endLength,
            final EdgeRoutingMode mode, final boolean mixedSizes) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, MrTreeOptions.ALGORITHM_ID);
        graph.setProperty(CoreOptions.DIRECTION, direction);
        graph.setProperty(CoreOptions.SPACING_NODE_NODE, nodeGap);
        graph.setProperty(CoreOptions.SPACING_EDGE_NODE, 20d);
        graph.setProperty(MrTreeOptions.EDGE_END_TEXTURE_LENGTH, endLength);
        graph.setProperty(MrTreeOptions.EDGE_ROUTING_MODE, mode);
        graph.setProperty(MrTreeOptions.WEIGHTING, OrderWeighting.MODEL_ORDER);
        ElkNode root = ElkGraphUtil.createNode(graph);
        root.setDimensions(150, 70);
        for (int index = 0; index < 4; index++) {
            ElkNode child = ElkGraphUtil.createNode(graph);
            child.setDimensions(mixedSizes && index == 0 ? 37 : 150, mixedSizes && index == 0 ? 57 : 70);
            ElkGraphUtil.createSimpleEdge(root, child);
        }
        return graph;
    }

    private static void layout(final ElkNode graph) {
        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
    }

    private void assertSegment(final KVector start, final KVector end, final double length) {
        assertEquals("Segment X", flowX * length, end.x - start.x, EPSILON);
        assertEquals("Segment Y", flowY * length, end.y - start.y, EPSILON);
    }

    private static void assertPlacementEquals(final ElkNode expected, final ElkNode actual) {
        assertEquals(expected.getWidth(), actual.getWidth(), EPSILON);
        assertEquals(expected.getHeight(), actual.getHeight(), EPSILON);
        assertEquals(expected.getChildren().size(), actual.getChildren().size());
        for (int i = 0; i < expected.getChildren().size(); i++) {
            ElkNode before = expected.getChildren().get(i);
            ElkNode after = actual.getChildren().get(i);
            assertEquals(before.getX(), after.getX(), EPSILON);
            assertEquals(before.getY(), after.getY(), EPSILON);
            assertEquals(before.getWidth(), after.getWidth(), EPSILON);
            assertEquals(before.getHeight(), after.getHeight(), EPSILON);
        }
    }

    private static void assertRoutesEqual(final ElkNode expected, final ElkNode actual) {
        assertEquals(expected.getContainedEdges().size(), actual.getContainedEdges().size());
        for (int i = 0; i < expected.getContainedEdges().size(); i++) {
            List<KVector> before = points(expected.getContainedEdges().get(i));
            List<KVector> after = points(actual.getContainedEdges().get(i));
            assertEquals(before.size(), after.size());
            for (int j = 0; j < before.size(); j++) {
                assertPointEquals(before.get(j), after.get(j));
            }
        }
    }

    private static void assertPointEquals(final KVector expected, final KVector actual) {
        assertEquals(expected.x, actual.x, EPSILON);
        assertEquals(expected.y, actual.y, EPSILON);
    }

    private static List<KVector> points(final ElkEdge edge) {
        ElkEdgeSection section = edge.getSections().get(0);
        List<KVector> result = new ArrayList<>();
        result.add(new KVector(section.getStartX(), section.getStartY()));
        for (ElkBendPoint bend : section.getBendPoints()) {
            result.add(new KVector(bend.getX(), bend.getY()));
        }
        result.add(new KVector(section.getEndX(), section.getEndY()));
        return result;
    }
}
