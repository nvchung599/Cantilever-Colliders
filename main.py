
import math
import matplotlib.pyplot as plt
import statistics

class Element:

    """

    """

    def __init__(self,
    
            L,    
            E,    
            I,    
            #V,    
            #A,    
            #M,    
            #ro,   
            #k,    
            #theta,
                  
            x_beg,
            y_beg,
            a_beg,
            
            #x_end,
            #y_end,
            #a_end,

            #x_con,
            #y_con,

            #F_mag,
            #F_ang

            ):

        self.L = L      
        self.E = E
        self.I = I
        self.V = 0
        self.A = 0
        self.M_root = 0
        self.M_avg = 0
        self.ro = 0
        self.k = 0
        self.theta = 0

        self.x_beg = x_beg
        self.y_beg = y_beg
        self.a_beg = a_beg
        self.a_beg_noload = a_beg

        self.x_end = x_beg + L * math.cos(a_beg)
        self.y_end = y_beg + L * math.sin(a_beg)
        self.a_end = a_beg

        self.x_con = 0
        self.y_con = 0

        self.F_ext_mag = 0
        self.F_ext_ang = 0

        self.F_int_mag = 0
        self.F_int_ang = 0
        self.M_int = 0

        self.F_net_mag = 0
        self.F_net_ang = 0

    def statics(self):

        # vector sum ext/int forces, then transform to VAM
        #print(self.F_ext_mag * math.cos(self.F_ext_ang))
        #print(self.F_int_mag * math.cos(self.F_int_ang))
        #print(self.F_ext_mag * math.sin(self.F_ext_ang))
        #print(self.F_int_mag * math.sin(self.F_int_ang))

        F_net_x = (self.F_ext_mag * math.cos(self.F_ext_ang)) + (self.F_int_mag * math.cos(self.F_int_ang))
        F_net_y = (self.F_ext_mag * math.sin(self.F_ext_ang)) + (self.F_int_mag * math.sin(self.F_int_ang))
        self.F_net_ang = math.atan2(F_net_y, F_net_x)                                                            
        self.F_net_mag = math.sqrt(F_net_x**2 + F_net_y**2)

        self.V = self.F_net_mag * math.sin(self.F_net_ang - self.a_beg) # - shear creates frown
        self.A = self.F_net_mag * math.cos(self.F_net_ang - self.a_beg) # - axial creates compression
        self.M_root = (self.M_int) + (self.L * self.V) # End (root side) moment of this segment
        self.M_avg = (self.M_root + self.M_int) / 2
        

        #print(self.V)
        #print(self.A)
        #print(self.M_root)
        #print(self.M_avg)

    def deflect(self):
        if self.M_avg != 0:
            self.ro = self.E * self.I / self.M_avg
        else:
            self.ro = 99999999999999999999999999999
        self.k = 1 / self.ro
        self.theta = self.L / self.ro

        # solve for new endpoint of beam segment (arc section), on this segment's reference frame (x axis coincident to segment beginning angle)
        seg_ref_frame_x_new = self.ro * math.sin(self.theta)
        seg_ref_frame_y_new = self.ro - self.ro * math.cos(self.theta)

        # solve for x and y segment contribution on the global axis system
        self.x_con = (seg_ref_frame_x_new * math.cos(self.a_beg)) + (seg_ref_frame_y_new * math.cos(self.a_beg))
        self.y_con = (seg_ref_frame_x_new * math.sin(self.a_beg)) + (seg_ref_frame_y_new * math.sin(self.a_beg))

        # Force a_end to lie in [0, 2π)
        self.a_end = (self.a_beg + self.theta) % (2 * math.pi)

        self.x_end = self.x_con + self.x_beg
        self.y_end = self.y_con + self.y_beg

    def zero_load(self):
        self.F_ext_mag = 0
        self.F_ext_ang = 0
        self.F_int_mag = 0
        self.F_int_ang = 0
        
    def load(self, force_magnitude, force_angle):
        # If there's effectively no existing load, just store the new load
        if abs(self.F_ext_mag) < 1e-14:
            self.F_ext_mag = force_magnitude
            self.F_ext_ang = force_angle
            return

        # Otherwise, combine the existing and the new loads via vector addition

        # Convert current load to x-y
        Fx_old = self.F_ext_mag * math.cos(self.F_ext_ang)
        Fy_old = self.F_ext_mag * math.sin(self.F_ext_ang)

        # Convert the new load to x-y
        Fx_new = force_magnitude * math.cos(force_angle)
        Fy_new = force_magnitude * math.sin(force_angle)

        # Sum them
        Fx_result = Fx_old + Fx_new
        Fy_result = Fy_old + Fy_new

        # Convert back to polar
        self.F_ext_mag = math.sqrt(Fx_result**2 + Fy_result**2)
        self.F_ext_ang = math.atan2(Fy_result, Fx_result)

    def react(self, force_magnitude, force_angle, moment):
        self.F_int_mag = force_magnitude
        self.F_int_ang = force_angle
        self.M_int = moment

    def inherit(self, x, y, a):
        self.x_beg = x
        self.y_beg = y
        self.a_beg = self.a_beg_noload + a   

class Beam:
    
    def __init__(self, W, H, dL, E):
        self.dL = dL
        self.I = (W * H**3) / 12
        self.E = E
        self.elements = []
        self.x_cur = 0
        self.y_cur = 0

    def mod_properties(self, W, H, dL, E):
        self.dL = dL
        self.I = (W * H**3) / 12
        self.E = E
        
    def cad_straight(self, L, a):
        el_count = int(L/self.dL)

        el_x_con = self.dL * math.cos(a)
        el_y_con = self.dL * math.sin(a)
        
        for i in range(el_count):
            self.elements.append(Element(self.dL, self.E, self.I, self.x_cur+i*el_x_con, self.y_cur+i*el_y_con, a))

        self.x_cur += el_x_con * el_count
        self.y_cur += el_y_con * el_count

    def node_coords(self):
        xs = []
        ys = []

        xs.append(self.elements[0].x_beg)
        ys.append(self.elements[0].y_beg)

        for element in self.elements:
            xs.append(element.x_end)
            ys.append(element.y_end)

        return xs, ys

    def translate(self, x, y):
        for element in self.elements:
            element.x_beg += x
            element.y_beg += y
            element.x_end += x
            element.y_end += y

    def propagate_statics(self):

        for i in reversed(range(len(self.elements))):
            
            # tip element
            if i == len(self.elements) - 1:
                self.elements[i].statics()
            # root and mid elements
            if i < len(self.elements) - 1:

                F_neighbor_mag = self.elements[i+1].F_net_mag
                F_neighbor_ang = self.elements[i+1].F_net_ang
                M_root_neighbor = self.elements[i+1].M_root

                self.elements[i].react(F_neighbor_mag, F_neighbor_ang, M_root_neighbor)
                self.elements[i].statics()


    def propagate_deflections(self):

        #accumulated_angle = self.elements[0].a_beg
        accumulated_angle = 0

        for i in range(len(self.elements)):
            
            # tip element
            if i == len(self.elements) - 1:
                self.elements[i].deflect()

            # root and mid elements
            if i < len(self.elements) - 1:

                self.elements[i].deflect()
                accumulated_angle += (self.elements[i].a_end - self.elements[i].a_beg) % (2*math.pi)                               
                self.elements[i+1].inherit(self.elements[i].x_end, self.elements[i].y_end, accumulated_angle)  
            
            #print(str(self.elements[i].x_end) + "   " + str(self.elements[i].y_end))

    def plot_beam(self):
        x_coords = [self.elements[0].x_beg]
        y_coords = [self.elements[0].y_beg]

        for element in self.elements:
            x_coords.append(element.x_end)
            y_coords.append(element.y_end)

        plt.figure(figsize=(10, 5))
        plt.plot(x_coords, y_coords, marker='o', label='Beam Elements')
        plt.title('Beam Deflection Plot')
        plt.xlabel('X Position')
        plt.ylabel('Y Position')
        plt.axhline(0, color='black', linewidth=0.5, linestyle='--')
        plt.axvline(0, color='black', linewidth=0.5, linestyle='--')
        plt.grid(True, linestyle='--', alpha=0.6)
        plt.legend()
        plt.show()

class Pair:
    def __init__(self, beam_primary: Beam, beam_secondary: Beam, collision_direction, contact_tolerance):
        self.beam_primary = beam_primary
        self.beam_secondary = beam_secondary

        self.primary_x_orientation = None
        self.secondary_x_orientation = None

        self.contact_tolerance = contact_tolerance

        #if primary beam points at right two quadrants
        if beam_primary.elements[0].a_beg == math.pi/2 or beam_primary.elements[0].a_beg == math.pi*1.5:
            raise ValueError("start of primary beam must point at right or left quadrants, cannot be vertical")
        elif beam_primary.elements[0].a_beg < 0 or beam_primary.elements[0].a_beg > math.pi*2:
            raise ValueError("start of primary beam angle must be between [0,2pi]")
        elif beam_primary.elements[0].a_beg < math.pi/2 or beam_primary.elements[0].a_beg > math.pi*1.5:
            self.primary_x_orientation = 1
        else:
            self.primary_x_orientation = -1
    

        #if secondary beam points at right two quadrants
        if beam_secondary.elements[0].a_beg == math.pi/2 or beam_secondary.elements[0].a_beg == math.pi*1.5:
            raise ValueError("start of secondary beam must point at right or left quadrants, cannot be vertical")
        elif beam_secondary.elements[0].a_beg < 0 or beam_secondary.elements[0].a_beg > math.pi*2:
            raise ValueError("start of secondary beam angle must be between [0,2pi]")
        elif beam_secondary.elements[0].a_beg < math.pi/2 or beam_secondary.elements[0].a_beg > math.pi*1.5:
            self.secondary_x_orientation = 1
        else:
            self.secondary_x_orientation = -1


        self.secondary_heading = None
        if collision_direction == "primary above":
            print(collision_direction)
            self.secondary_heading = 1
        elif collision_direction == "primary below":
            print(collision_direction)
            self.secondary_heading = -1
        else:
            raise ValueError("invalid input")

        self.polygons = []

        self.xs_primary = None
        self.ys_primary = None
        self.xs_secondary = None
        self.ys_secondary = None

        self.contacts_cur = []
        self.contacts_old = []

        self.external_loads = []

    #def plot_beams(self):
    #    """
    #    Plots both the primary and secondary beams on the same figure.
    #    """
    #    # Get beam node coordinates
    #    xs_p, ys_p = self.beam_primary.node_coords()
    #    xs_s, ys_s = self.beam_secondary.node_coords()

    #    # Create a new figure
    #    plt.figure(figsize=(8, 6))

    #    # Plot the primary beam
    #    plt.plot(xs_p, ys_p, marker='o', color='blue', label='Primary Beam')

    #    # Plot the secondary beam
    #    plt.plot(xs_s, ys_s, marker='s', color='red', label='Secondary Beam')

    #    # Cosmetics
    #    plt.title("Primary and Secondary Beams")
    #    plt.xlabel("X Position")
    #    plt.ylabel("Y Position")
    #    plt.grid(True, linestyle='--', alpha=0.6)
    #    plt.legend()

    #    # Optionally set equal aspect for less distortion
    #    plt.axis('equal')

    #    # Show the plot
    #    plt.show()

    def plot_beams(self, arrow_scale=0.01):
        """
        Plots both the primary and secondary beams on the same figure, 
        and draws arrows representing each element's external load.
    
        :param arrow_scale: a scaling factor for the arrow lengths (tweak as needed).
        """
        # 1) Get beam node coordinates
        xs_p, ys_p = self.beam_primary.node_coords()
        xs_s, ys_s = self.beam_secondary.node_coords()

        # 2) Create a new figure
        plt.figure(figsize=(8, 6))

        # 3) Plot the primary beam
        plt.plot(xs_p, ys_p, marker='o', color='blue', label='Primary Beam')

        # 4) Plot the secondary beam
        plt.plot(xs_s, ys_s, marker='s', color='red', label='Secondary Beam')

        # 5) Draw force arrows for primary beam
        for element in self.beam_primary.elements:
            if element.F_ext_mag > 1e-12:  # skip if force is essentially zero
                Fx = element.F_ext_mag * math.cos(element.F_ext_ang)
                Fy = element.F_ext_mag * math.sin(element.F_ext_ang)

                # Choose where to place the arrow; here we use the element's end node
                x_start = element.x_end
                y_start = element.y_end

                dx = Fx * arrow_scale
                dy = Fy * arrow_scale

                plt.arrow(
                    x_start, y_start, dx, dy,
                    width=0.01,
                    length_includes_head=True,
                    facecolor='blue',
                    edgecolor='none',
                    alpha=0.7
                )

        # 6) Draw force arrows for secondary beam
        for element in self.beam_secondary.elements:
            if element.F_ext_mag > 1e-12:  # skip if force is essentially zero
                Fx = element.F_ext_mag * math.cos(element.F_ext_ang)
                Fy = element.F_ext_mag * math.sin(element.F_ext_ang)

                x_start = element.x_end
                y_start = element.y_end

                dx = Fx * arrow_scale
                dy = Fy * arrow_scale

                plt.arrow(
                    x_start, y_start, dx, dy,
                    width=0.01,
                    length_includes_head=True,
                    facecolor='red',
                    edgecolor='none',
                    alpha=0.7
                )

        # 7) Cosmetics
        plt.title("Primary and Secondary Beams + Force Vectors")
        plt.xlabel("X Position")
        plt.ylabel("Y Position")
        plt.grid(True, linestyle='--', alpha=0.6)
        plt.legend()

        # 8) Optionally set equal aspect for less distortion
        plt.axis('equal')

        # 9) Show the plot
        plt.show()



    def zero_loads(self):
        # 1) Clear loads on all elements in both beams
        for element in self.beam_primary.elements:
            element.zero_load()
        for element in self.beam_secondary.elements:
            element.zero_load()

    def apply_contacts(self):
        """
        1) For each beam (primary and secondary), set all element loads to zero 
           via element.load(0, 0).
        2) For each contact in self.contacts, apply a nonzero load to the 
           involved elements:
             contact.primary_element.load(self.force_magnitude,   self.force_angle_primary)
             contact.secondary_element.load(self.force_magnitude, self.force_angle_secondary)
        """

        # 1) Clear loads on all elements in both beams
        for element in self.beam_primary.elements:
            element.load(0, 0)
        for element in self.beam_secondary.elements:
            element.load(0, 0)

        # 2) Apply contact loads to the relevant elements
        #    (Assumes self.force_magnitude, self.force_angle_primary, and 
        #     self.force_angle_secondary are defined in this Pair or set elsewhere)
        for contact in self.contacts_cur:
            contact.primary_element.load(contact.force_magnitude, contact.force_angle_primary)
            contact.secondary_element.load(contact.force_magnitude, contact.force_angle_secondary)

    def kith_2(self, y_target_root, y_increment, F_increment):
        
        xs_primary, ys_primary = self.beam_primary.node_coords() 
        xs_secondary, ys_secondary = self.beam_secondary.node_coords() 

        # this conditional loop adapts to either +Y or -Y secondary beam movement
        while (
            self.secondary_heading
            * self.beam_secondary.elements[0].y_beg
            < self.secondary_heading
            * y_target_root
        ):
            
            #reset loads, zero deflections 
            self.zero_loads() 
            self.beam_primary.propagate_statics()
            self.beam_primary.propagate_deflections()
            self.beam_secondary.propagate_statics()
            self.beam_secondary.propagate_deflections()

            #apply external loads, and associated deflections
            self.apply_external_loads()
            self.beam_primary.propagate_statics()
            self.beam_primary.propagate_deflections()
            self.beam_secondary.propagate_statics()
            self.beam_secondary.propagate_deflections()

            self.beam_secondary.translate(0, y_increment * self.secondary_heading) 
            self.detect_collision() # creates collision polygons

            if len(self.polygons) == 0:
                continue
            else:
                self.process_collisions()
                self.assign_contact() # creates contact objects  
                max_tries = 10000
                force_contact = 0
                #self.plot_beams()
                while max_tries > 0:

                    self.contacts_cur[0].update_contact()
                    self.contacts_cur[0].tune_force(F_increment)
                    
                    #apply contacts, and associated deflections
                    self.apply_contacts()
                    self.beam_primary.propagate_statics()
                    self.beam_primary.propagate_deflections()
                    self.beam_secondary.propagate_statics()
                    self.beam_secondary.propagate_deflections()

                    max_tries -= 1
                    if max_tries == 0:
                        raise ValueError("max tries on collision resolver exceeded")
                    
                    self.detect_collision() #check if this update cycle resolved the collision
                    if len(self.polygons) > 0:   # if the collision/polygon box is still there, then make a new poly
                        self.process_collisions()
                        force_contact = self.contacts_cur[0].force_magnitude    #record the current contact force
                     
                        self.contacts_cur[0].primary_element.F_ext_mag = 0      #zero the old contact element ext forces
                        self.contacts_cur[0].secondary_element.F_ext_mag = 0

                        self.assign_contact()                                   #reassign new elements to new contact
                        self.contacts_cur[0].force_magnitude = force_contact    #the new contact polygon inherits the old force
                        #if max_tries % 5 == 0:
                        #    self.plot_beams()

                    else:
                        break # no poly means we broke contact, this is "converged"
                
                #if self.assess_contact_consensus():
                #    self.plot_beams()
                self.plot_beams()

    def kith_1(self, y_target_root, y_increment, F_increment):
        
        xs_primary, ys_primary = self.beam_primary.node_coords() 
        xs_secondary, ys_secondary = self.beam_secondary.node_coords() 

        # this conditional loop adapts to either +Y or -Y secondary beam movement
        while (
            self.secondary_heading
            * self.beam_secondary.elements[0].y_beg
            < self.secondary_heading
            * y_target_root
        ):
            
            #reset loads, zero deflections 
            self.zero_loads() 
            self.beam_primary.propagate_statics()
            self.beam_primary.propagate_deflections()
            self.beam_secondary.propagate_statics()
            self.beam_secondary.propagate_deflections()

            #apply external loads, and associated deflections
            self.apply_external_loads()
            self.beam_primary.propagate_statics()
            self.beam_primary.propagate_deflections()
            self.beam_secondary.propagate_statics()
            self.beam_secondary.propagate_deflections()

            self.beam_secondary.translate(0, y_increment * self.secondary_heading) 
            self.detect_collision() # creates collision polygons

            if len(self.polygons) == 0:
                continue
            else:
                self.process_collisions()
                self.assign_contact() # creates contact objects  
                max_tries = 1000
                while max_tries > 0 and self.assess_contact_consensus() == False:

                    if len(self.contacts_cur) > 0:
                        for contact in self.contacts_cur: 
                            contact.update_contact()
                            contact.tune_force(F_increment)

                    #apply contacts, and associated deflections
                    self.apply_contacts()
                    self.beam_primary.propagate_statics()
                    self.beam_primary.propagate_deflections()
                    self.beam_secondary.propagate_statics()
                    self.beam_secondary.propagate_deflections()
                    max_tries -= 1
                    if max_tries == 0:
                        raise ValueError("max tries on collision resolver exceeded")
                
                if self.assess_contact_consensus():
                    self.plot_beams()

    def external_load(self, label, index, F_magnitude, F_angle):
        self.external_loads.append((label, index, F_magnitude, F_angle))

    def apply_external_loads(self):
        """
        For each load entry in self.external_loads, we add the new load vector 
        (F_add at angle a_add) to the existing load (F_old at angle a_old) on 
        the indicated beam element. Then we update that element's total external 
        load with the resultant vector (F_new, a_new).

        The 'load' tuple is assumed to have the form:
            (beam_identifier, element_index, F_add, a_add)
        where beam_identifier is either 'primary' or 'secondary'.
        """
        import math

        for load in self.external_loads:
            beam_id = load[0]       # 'primary' or 'secondary'
            index   = load[1]       # element index
            force   = load[2]       # new load magnitude
            angle   = load[3]       # new load angle in radians

            # Decide which beam to update
            if beam_id == "primary":
                target_element = self.beam_primary.elements[index]
            elif beam_id == "secondary":
                target_element = self.beam_secondary.elements[index]
            else:
                raise ValueError(f"Unknown beam identifier: {beam_id}")

            # Update the element's load
            target_element.load(force, angle)

    def assess_contact_consensus(self):
        if len(self.contacts_cur) == 0:
            raise ValueError("no contacts to assess")
        else:
            contact_consensus = True
            for contact in self.contacts_cur:
                if contact.assess_contact() != 0:
                    contact_consensus = False
            return contact_consensus

    def detect_collision(self):

        self.polygons = []

        self.update_nodes()

        i = 0
        j = 0
        
        collision_active = False

        xs_p = []
        ys_p = []
        xs_s = []
        ys_s = []

        while i < len(self.xs_primary) and j < len(self.xs_secondary):
        
            if collision_active == False:
                # aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
                # if no overlap
                if self.ys_primary[i] * self.secondary_heading > self.ys_secondary[j]: 

                    if self.xs_primary[i] > self.xs_secondary[j]: 
                        j += 1
                    else:
                        i += 1

                    #print("a")
            
                # bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb
                # if collision starts
                else: 
                    collision_active = True
                    # step and remember coords
                    if self.xs_primary[i] > self.xs_secondary[j]: 
                        xs_s.append(self.xs_secondary[j])
                        ys_s.append(self.ys_secondary[j])
                        j += 1
                    else:
                        xs_p.append(self.xs_primary[i])
                        ys_p.append(self.ys_primary[i])
                        i += 1
                    #print("b")

            elif collision_active:
                # cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
                # if overlap ends, create the polygon
                if self.ys_primary[i] * self.secondary_heading > self.ys_secondary[j]:
                    # create polygon
                    if len(xs_p) > 1:
                        self.polygons.append(Polygon(xs_p, ys_p, xs_s, ys_s, self.secondary_heading))
                    # reset temp arrays
                    xs_p = []
                    ys_p = []
                    xs_s = []
                    ys_s = []
                    collision_active = False

                    if self.xs_primary[i] > self.xs_secondary[j]: 
                        j += 1
                    else:
                        i += 1

                    #print("c")

                # ddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddd
                # we are still collided
                else: 
                    # step and remember coords
                    if self.xs_primary[i] > self.xs_secondary[j]: 
                        xs_s.append(self.xs_secondary[j])
                        ys_s.append(self.ys_secondary[j])
                        j += 1
                    else:
                        xs_p.append(self.xs_primary[i])
                        ys_p.append(self.ys_primary[i])
                        i += 1
                    #print("d")

    def process_collisions(self):
        if len(self.polygons) > 0:
            for poly in self.polygons:
                poly.get_slope()
                poly.get_centroid()
                poly.get_normal()
                poly.get_contact()

    def update_nodes(self):

        self.xs_primary, self.ys_primary = self.beam_primary.node_coords() 
        self.xs_secondary, self.ys_secondary = self.beam_secondary.node_coords() 

        if self.primary_x_orientation == -1:
            self.xs_primary = list(reversed(self.xs_primary))
            self.ys_primary = list(reversed(self.ys_primary))

        if self.secondary_x_orientation == -1:
            self.xs_secondary = list(reversed(self.xs_secondary))
            self.ys_secondary = list(reversed(self.ys_secondary))

    def assign_contact(self):
        #assume that polygons already have populated x and y contact values below
        #self.polygons[i].x_contact_primary
        #self.polygons[i].y_contact_primary
        #self.polygons[i].x_contact_secondary
        #self.polygons[i].y_contact_secondary
        #each of the two xy pairs describes a coordinate of a beam segment point end, whose address/pointer/reference I want to pull.
        #I want to init a Contact class object that stores this reference as a class attribute
        #with this reference I want to call the beam segment methods from within the Contact class object
        

        """
        For each polygon in self.polygons, retrieve the contact coordinates
        (x_contact_primary, y_contact_primary) and (x_contact_secondary, y_contact_secondary).
        Then find which Element in the beam_primary and beam_secondary each coordinate belongs to.
        Create Contact objects that reference those Elements, and store them in self.contacts.
        """
        self.contacts_old = self.contacts_cur
        self.contacts_cur = []
        for poly in self.polygons:
            # 1) Extract the contact coordinates from the polygon
            x_cp = poly.x_contact_primary
            y_cp = poly.y_contact_primary
            x_cs = poly.x_contact_secondary
            y_cs = poly.y_contact_secondary

            # 2) Find the actual elements in each beam whose coords match
            elem_p = self._find_element_by_coord(self.beam_primary, x_cp, y_cp)
            elem_s = self._find_element_by_coord(self.beam_secondary, x_cs, y_cs)

            # 3) Create a new Contact object
            contact_obj = Contact(
                elem_p,
                elem_s,
                self.secondary_heading,
                poly.normal_primary,
                poly.normal_secondary,
                self.contact_tolerance,
                poly.slope_primary
            )

            # 4) Save it
            self.contacts_cur.append(contact_obj)

    def _find_element_by_coord(self, beam, x_coord, y_coord, tol=1e-9):
        """
        Return the first Element in 'beam.elements' whose (x_beg, y_beg) or (x_end, y_end)
        matches (x_coord, y_coord) within 'tol'. 
        Raises ValueError if no match is found.
        """
        for element in beam.elements:
            # Check the 'end' coordinate
            dist_end = math.hypot(element.x_end - x_coord, element.y_end - y_coord)
            if dist_end < tol:
                return element

        # If none matched within the tolerance, raise an error or return None
        raise ValueError(
            f"No element found in beam whose start/end matches "
            f"({x_coord:.4f}, {y_coord:.4f}) within tol={tol}"
        )




class Polygon:
    def __init__(self, xs_primary, ys_primary, xs_secondary, ys_secondary, secondary_heading):

        self.xs_primary = xs_primary
        self.ys_primary = ys_primary
        self.xs_secondary = xs_secondary
        self.ys_secondary = ys_secondary
        self.xs_all = xs_primary + list(reversed(xs_secondary))
        self.ys_all = ys_primary + list(reversed(ys_secondary))
        self.secondary_heading = secondary_heading
        self.x_centroid = None
        self.y_centroid = None
        self.slope_primary = None
        self.normal_primary = None
        self.normal_secondary = None
        self.x_contact_primary = None
        self.y_contact_primary = None
        self.x_contact_secondary = None
        self.y_contact_secondary = None
        
        #find centroid
        #find normal angle
        #determine direction of collision (primary below or above)

    def get_slope(self):
        """
        Returns the 'weighted average slope' of the points in self.xs_primary, self.ys_primary,
        where each segment's slope is weighted by its 2D length.

        Vertical segments (dx == 0) are skipped in this example.
        """

        # If we have fewer than 2 points, return 0.0 or handle it otherwise.
        if len(self.xs_primary) < 2:
            return 0.0

        total_weighted_slope = 0.0
        total_distance = 0.0

        for i in range(len(self.xs_primary) - 1):
            x0, y0 = self.xs_primary[i], self.ys_primary[i]
            x1, y1 = self.xs_primary[i + 1], self.ys_primary[i + 1]

            dx = x1 - x0
            dy = y1 - y0

            # Calculate the 2D distance of this segment
            dist = math.sqrt(dx**2 + dy**2)

            if dist == 0.0:
                # This segment has no length, so skip it
                continue

            # If dx == 0, the slope is infinite or undefined.
            # Decide how to handle vertical segments. Here, we skip them.
            if dx == 0:
                continue

            # Calculate slope for this segment
            slope = dy / dx

            # Weight the slope by the segment length
            total_weighted_slope += slope * dist
            total_distance       += dist

        # Avoid division by zero if all segments were zero-length or vertical
        if total_distance == 0.0:
            return 0.0

        self.slope_primary = total_weighted_slope / total_distance

        return total_weighted_slope / total_distance
    
    def get_normal(self):
        """
        Return two angles (in radians) that are normal (perpendicular) to self.slope_primary,
        each constrained to [0, 2π).

        The slope corresponds to an angle = atan(slope).
        The two normals are angle + π/2 and angle - π/2.

        - If self.secondary_heading == +1, then normal_primary is the 'upper' normal
          (points above the x-axis), and normal_secondary is the 'lower' one.
        - If self.secondary_heading == -1, we swap these assignments.

        Returns:
            (normal_primary, normal_secondary): tuple of floats (in radians, each in [0, 2π)).
        """

        # Convert slope to an angle in the range (-π/2, π/2)
        angle = math.atan(self.slope_primary)

        # Compute the perpendicular directions
        normal_plus  = angle + math.pi / 2  # typically "up"
        normal_minus = angle - math.pi / 2  # typically "down"

        # Decide which is primary vs secondary based on secondary_heading
        if self.secondary_heading == 1:
            # primary = up, secondary = down
            normal_primary   = normal_plus
            normal_secondary = normal_minus
        else:
            # primary = down, secondary = up
            normal_primary   = normal_minus
            normal_secondary = normal_plus

        # Normalize each angle into [0, 2π)
        normal_primary   = normal_primary   % (2 * math.pi)
        normal_secondary = normal_secondary % (2 * math.pi)

        # Store results on self
        self.normal_primary   = normal_primary
        self.normal_secondary = normal_secondary

        return (normal_primary, normal_secondary)

    def get_centroid(self):
        """
        Computes and stores the centroid (x_centroid, y_centroid) of the polygon
        defined by self.xs_all and self.ys_all using the standard polygon centroid formula.
        
        The formula assumes a simple (non-self-intersecting) polygon.
        """

        # Ensure we have at least 3 points
        n = len(self.xs_all)
        if n < 3:
            # Degenerate polygon (line or point). 
            # Optionally handle this case differently if needed.
            self.x_centroid = 0.0
            self.y_centroid = 0.0
            return

        area_accumulator = 0.0
        cx_accumulator = 0.0
        cy_accumulator = 0.0

        # Loop over each edge from i to i+1 (with wrap-around)
        for i in range(n):
            j = (i + 1) % n  # next vertex index, wrapping around
            x_i, y_i = self.xs_all[i], self.ys_all[i]
            x_j, y_j = self.xs_all[j], self.ys_all[j]

            # Cross product for adjacent vertices
            cross = x_i * y_j - x_j * y_i
            area_accumulator += cross

            # Accumulate centroid components
            cx_accumulator += (x_i + x_j) * cross
            cy_accumulator += (y_i + y_j) * cross

        # The signed area is half of the accumulated cross product
        # (Positive if points are in counter-clockwise order, negative if clockwise)
        A = 0.5 * area_accumulator

        # To avoid dividing by zero in a degenerate case:
        if abs(A) < 1e-14:
            # Polygon might be collinear or invalid. Fallback:
            # e.g. use average of all points or set (0,0).
            # Simple fallback: average
            self.x_centroid = sum(self.xs_all) / n
            self.y_centroid = sum(self.ys_all) / n
            return

        # Centroid formulas
        cx = (1.0 / (6.0 * A)) * cx_accumulator
        cy = (1.0 / (6.0 * A)) * cy_accumulator

        # Store results
        self.x_centroid = cx
        self.y_centroid = cy

        # Optionally return them
        return (cx, cy)
    
    def get_contact(self):
        """
        For each normal (primary and secondary), find the point in the corresponding
        point set (xs_primary/ys_primary or xs_secondary/ys_secondary) that is 
        closest to the infinite line passing through (x_centroid, y_centroid) 
        and oriented at normal_primary or normal_secondary.

        Closest points are stored in:
            self.x_contact_primary,   self.y_contact_primary
            self.x_contact_secondary, self.y_contact_secondary
        """

        # 1) Prepare references
        cx, cy = self.x_centroid, self.y_centroid  # line origin

        # Directions for the two normals (unit vectors):
        # normal_primary and normal_secondary are angles in radians, already in [0, 2π) if desired
        vx_primary = math.cos(self.normal_primary)
        vy_primary = math.sin(self.normal_primary)

        vx_secondary = math.cos(self.normal_secondary)
        vy_secondary = math.sin(self.normal_secondary)

        # 2) Find the point in xs_primary, ys_primary closest to the line for normal_primary
        min_dist_primary = float('inf')
        idx_closest_primary = 0

        for i, (x_p, y_p) in enumerate(zip(self.xs_primary, self.ys_primary)):
            # Vector from centroid to this point
            dx = x_p - cx
            dy = y_p - cy

            # Distance from a point to a line can be computed via the absolute value
            # of the 2D cross product of (dx, dy) with the direction vector (vx, vy)
            # when the direction vector has length 1. That is:
            #
            #   distance = |(dx, dy) x (vx, vy)|
            #
            # The "2D cross product" (actually a scalar) is dx*vy - dy*vx.
            cross_val = dx * vy_primary - dy * vx_primary
            dist = abs(cross_val)  # direction vector is unit length => no division needed

            if dist < min_dist_primary:
                min_dist_primary = dist
                idx_closest_primary = i

        self.x_contact_primary = self.xs_primary[idx_closest_primary]
        self.y_contact_primary = self.ys_primary[idx_closest_primary]

        # 3) Find the point in xs_secondary, ys_secondary closest to the line for normal_secondary
        min_dist_secondary = float('inf')
        idx_closest_secondary = 0

        for i, (x_p, y_p) in enumerate(zip(self.xs_secondary, self.ys_secondary)):
            dx = x_p - cx
            dy = y_p - cy

            cross_val = dx * vy_secondary - dy * vx_secondary
            dist = abs(cross_val)

            if dist < min_dist_secondary:
                min_dist_secondary = dist
                idx_closest_secondary = i

        self.x_contact_secondary = self.xs_secondary[idx_closest_secondary]
        self.y_contact_secondary = self.ys_secondary[idx_closest_secondary]

    def plot_polygon(self, fill=True, color='orange', alpha=0.4):
        """
        Plots the polygon formed by self.xs_all and self.ys_all.
        
        :param fill: If True, fill the polygon area. Otherwise, just outline it.
        :param color: The face color (or line color) to use.
        :param alpha: Opacity for the polygon fill.
        """
        plt.figure(figsize=(6, 5))

        if fill:
            # Fill the polygon
            plt.fill(self.xs_all, self.ys_all, color=color, alpha=alpha, edgecolor='black')
        else:
            # Just outline the polygon
            plt.plot(self.xs_all + [self.xs_all[0]],  # Append first point to close
                     self.ys_all + [self.ys_all[0]],
                     color=color, marker='o', linestyle='-')

        # Cosmetic settings
        plt.title("Collision Polygon")
        plt.xlabel("X")
        plt.ylabel("Y")
        plt.grid(True, linestyle='--', alpha=0.6)
        plt.axis('equal')  # Keep aspect ratio square
        plt.show()

class Contact:
    """
    Stores references to the two Elements (primary and secondary) that come into contact,
    along with the (x, y) contact coordinates.
    """
    def __init__(
        self,
        primary_element, 
        secondary_element,
        secondary_heading,
        normal_primary,
        normal_secondary,
        contact_tolerance,
        slope_primary
    ):
        self.primary_element = primary_element
        self.secondary_element = secondary_element
        self.secondary_heading = secondary_heading
        self.slope_primary= slope_primary

        self.x_contact_primary = None
        self.y_contact_primary = None
        self.x_contact_secondary = None
        self.y_contact_secondary = None
        self.distance = None

        self.force_magnitude = 0
        self.force_angle_primary = normal_primary
        self.force_angle_secondary = normal_secondary
        self.contact_tolerance = contact_tolerance

        self.update_contact()

    def update_contact(self):
        """
        Re-computes the 'distance' from (x_contact_secondary, y_contact_secondary) to the
        infinite line defined by:
          - passing through (x_contact_primary, y_contact_primary)
          - slope = self.slope_primary

        The distance is negative if (x_contact_secondary, y_contact_secondary) lies
        in the half-plane behind self.normal_primary, and positive if it's in front.

        NOTE: We assume self.normal_primary is an angle in radians, so we can do
              normal_dir = (cos(normal_primary), sin(normal_primary)).
        """

        # Update the two contact coordinates
        self.x_contact_primary   = self.primary_element.x_end
        self.y_contact_primary   = self.primary_element.y_end
        self.x_contact_secondary = self.secondary_element.x_end
        self.y_contact_secondary = self.secondary_element.y_end

        # 1) Convert slope_primary -> line angle -> unit direction

        line_angle = math.atan(self.slope_primary)  # handle slope=∞ with care if needed
        dx_line = math.cos(line_angle)
        dy_line = math.sin(line_angle)

        # 2) Define the "normal" unit vector from normal_primary
        dx_normal = math.cos(self.force_angle_primary)  # or self.normal_primary if stored that way
        dy_normal = math.sin(self.force_angle_primary)

        # 3) Vector from primary -> secondary
        dx_sec = self.x_contact_secondary - self.x_contact_primary
        dy_sec = self.y_contact_secondary - self.y_contact_primary

        # 4) Signed cross product:
        #    cross = (dx_sec, dy_sec) x (dx_line, dy_line)
        #    Because line_dir is a unit vector, |cross| = perpendicular distance
        cross_val = dx_sec * dy_line - dy_sec * dx_line
        distance_raw = abs(cross_val)  # we want magnitude for the distance

        # 5) Decide sign using the dot product with 'normal_primary'
        dot_val = dx_sec * dx_normal + dy_sec * dy_normal
        if dot_val >= 0:
            # same side as normal -> positive
            self.distance = distance_raw
        else:
            # behind normal -> negative
            self.distance = -distance_raw

    def tune_force(self, F_increment):
        contact_condition = self.assess_contact()
        if contact_condition == -1:
            self.decay(F_increment)
            #print(1)
        elif contact_condition == 0:
            #print(0)
            donothing = None 
        elif contact_condition == 1:
            self.force_magnitude += F_increment
            #print(-1)
        
    def decay(self, F_increment):
        if self.force_magnitude > 0:
            self.force_magnitude -= F_increment
        else:
            self.force_magnitude = 0

    def assess_contact(self):
        """
        contact condition legend:
        +1   clearance
        0    contact
        -1   interference
        """
        if self.distance > self.contact_tolerance:
            return 1
        elif self.distance < -self.contact_tolerance:
            return -1
        else:
            return 0

    def debug_print(self):
        """
        Example method. You can do anything here, such as calling
        self.primary_element.statics() or self.secondary_element.deflect(), etc.
        """
        print("Contact Info:")
        print(f"  Primary Element:   {self.primary_element}")
        print(f"    Contact coords: ({self.x_contact_primary}, {self.y_contact_primary})")
        print(f"  Secondary Element: {self.secondary_element}")
        print(f"    Contact coords: ({self.x_contact_secondary}, {self.y_contact_secondary})")



# Sharp
if(0):
    beam_1 = Beam(0.025, 0.025, 0.01, 5000000000)
    beam_1.cad_straight(1, 0)
    resolution = 10
    for i in range(resolution):
        beam_1.cad_straight(0.5/resolution, (i/resolution)*math.pi * 0.25)

    
    beam_2 = Beam(0.025, 0.025, 0.005, 5000000000)
    beam_2.cad_straight(1, math.pi)
    #beam_2.cad_straight(0.5, math.pi * 1.25)
    for i in range(resolution):
        beam_2.cad_straight(0.5/resolution, (i/resolution)*math.pi * 0.25 + math.pi)
    beam_2.translate(1.5, -0.25)
    

    my_pair = Pair(beam_1, beam_2, "primary above", 1E-13)
    
    my_pair.plot_beams()

    #my_pair.external_load("secondary", 99, 50, math.pi*0.5)
    my_pair.kith_2(0.08, 0.011, 1)

# CUR




if(0):

    my_beam = Beam(0.025, 0.025, 0.01, 5000000000)
    my_beam.cad_straight(1,math.pi*1.25)
    my_beam.cad_straight(0.3,math.pi*1.35)
    print(my_beam.elements[0].a_beg)
    print(my_beam.elements[0].a_beg_noload)
    my_beam.elements[9].load(80, 1.501*math.pi)
    my_beam.elements[99].load(80, 1.50*math.pi)
    my_beam.elements[50].load(200, 0.5*math.pi)
    my_beam.plot_beam()
    for i in range(1):
        my_beam.propagate_statics()
        my_beam.propagate_deflections()
        print(my_beam.elements[99].y_end)

    my_beam.plot_beam()
    my_beam.translate(1,1)
    my_beam.plot_beam()

#DOUBLE LOBE
if(1):
    beam_1 = Beam(0.025, 0.025, 0.01, 500000000000)
    beam_1.cad_straight(1.5, 0)
    beam_1.cad_straight(0.5, math.pi * 0.25)
    
    beam_2 = Beam(0.025, 0.025, 0.01, 5000000000)
    beam_2.cad_straight(0.25, math.pi)
    beam_2.cad_straight(0.2, math.pi*0.75)
    beam_2.cad_straight(0.1, math.pi)
    beam_2.cad_straight(0.2, math.pi*1.25)
    beam_2.cad_straight(0.25, math.pi)
    beam_2.cad_straight(0.3, math.pi*0.75)
    beam_2.cad_straight(0.1, math.pi)
    beam_2.cad_straight(0.3, math.pi*1.25)
    beam_2.translate(1.5, -0.32)

    my_pair = Pair(beam_1, beam_2, "primary above", 0.01)
    
    my_pair.plot_beams()

    my_pair.kith_1(0.25, 0.01, 0.001)

# double lobe problem, disclaimer
# cantilever changing contact angle
# laser welding tolerance analysis, why downholders are needed
# variable cross section beam



#illustrate force vectors, show magnitude
#generate animation
#plot force and stress vs travel
    #append array in Pair every increment loop in kith      Y travel, Stress, Contact Force
#downhold force with contact forces