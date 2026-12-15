clc;
close all;
clearvars;


%  GRID

% Length of domain
Lx = 15; % in x-direction
Ly = 10; % in y-direction

% Number of grid points
M = 100; % in x-direction
N = 100; % in y-direction

% Step size or spacing
h = Lx/(M - 1); % in x-direction
k = Ly/(N - 1); % in y-direction


% grid of coordinates
x = linspace(0,Lx,M); % x-coordinates 
y = linspace(0,Ly,N); % y-coordinates

[X, Y] = meshgrid(x, y); % Grid


% CHOICE

while(1)
    fprintf('Please enter-\n1 for calculating gravitational potential distribution\n');
    fprintf('2 for calculating electrostatic potential distribution\n');
    fprintf('3 for calculating magnetostatic potential distribution\n');
    fprintf('0 for exit.\n');
    
    while(1)
        choice=input('\nchoice:');
        if(choice==1 || choice==2 || choice==3 || choice==0)
            break;
        
        else
            fprintf('Wrong input. Please enter the values correctly.\n');
        end
    end
  

% GRAVITATIONAL POTENTIAL 

    if (choice==1)

        % Constants
        G = 6.67430e-11; % gravitational constant
        
        % Initializing gravitational potential
        phi = zeros(M, N);
        
        % An arbitrary function for mass density rho as a function of x and y
        rho_function = input('Enter mass density (rho): '); % function

        % Mass density rho at each grid point
        rho = rho_function(X, Y) .* ones(size(phi));
        
        
        % Input boundary conditions
        phi_top = input('Enter The Top Potential:'); % potential at the top boundary
        phi_bottom = input('Enter The Bottom Potential:'); % potential at the bottom boundary
        phi_left = input('Enter The Left Potential:'); % potential at the left boundary
        phi_right = input('Enter The Right Potential:'); % potential at the right boundary

        % Apply boundary conditions
        phi(1,:) = phi_top;
        phi(end,:) = phi_bottom;
        phi(:,1) = phi_left;
        phi(:,end) = phi_right;

        % Apply corner values of grid (Average)
        phi(1,1) = (phi_top + phi_left)/2; % Top-left corner
        phi(1,end) = (phi_top + phi_left)/2; % Top-right corner
        phi(end,1) = (phi_top + phi_left)/2; % Bottom-left corner
        phi(end,end) = (phi_top + phi_left)/2; % Bottom-right corner


        % Iteration for FDM
        iter = 0;
        tolerance = 1e-8; % tolerance for convergence
        while (1)
            phi_old = phi;
            for i = 2:N-1
                for j = 2:M-1
                    % Update phi using Poisson's equation by FDM 
                    phi(i, j) = (1/(2/h^2 + 2/k^2)) * ( (phi_old(i-1,j) + phi_old(i+1,j))/h^2 + (phi_old(i,j-1) + phi_old(i,j+1))/k^2 - 4*pi*G*rho(i,j));
                end
            end
        
            % Check difference for convergence
            if max(abs(phi(:)-phi_old(:))) < tolerance
                break;
            end
        iter = iter +1;   
        end
        
        % check iterations completed
        disp(iter);
        
        % Plot the gravitational potential distribution in contour plot
        figure(1)
        contourf(X, Y, phi, 100, 'LineColor', 'none');
        colorbar;
        set(gca, 'YDir', 'reverse');
        
        xlabel('x','FontSize',15);
        ylabel('y','FontSize',15);
        title('Gravitational Potential Distribution','FontSize',15);
    

% ELECTROSTATIC POTENTIAL

    elseif(choice==2)
       
        % Constants
        permitivity = 1; % Zero medium
        epsilon = permitivity*8.854e-12;
        
        % Initializing electrostatic potential
        phi = zeros(M, N);

        % An arbitrary function for charge density rho as a function of x and y
        rho_function = input('Enter charge density (rho): '); % function

        % Charge density rho at each grid point
        rho = rho_function(X, Y) .* ones(size(phi));
        

        % Input boundary conditions
        phi_top = input('Enter The Top Potential:'); % potential at the top boundary
        phi_bottom = input('Enter The Bottom Potential:'); % potential at the bottom boundary
        phi_left = input('Enter The Left Potential:'); % potential at the left boundary
        phi_right = input('Enter The Right Potential:'); % potential at the right boundary

        % Apply boundary conditions
        phi(1,:) = phi_top;
        phi(end,:) = phi_bottom;
        phi(:,1) = phi_left;
        phi(:,end) = phi_right;

        % Apply corner values of grid (Average)
        phi(1,1) = (phi_top + phi_left)/2; % Top-left corner
        phi(1,end) = (phi_top + phi_left)/2; % Top-right corner
        phi(end,1) = (phi_top + phi_left)/2; % Bottom-left corner
        phi(end,end) = (phi_top + phi_left)/2; % Bottom-right corner
        

        % Iteration for FDM
        iter = 0;
        tolerance = 1e-8; % tolerance for convergence
        while (1)
            phi_old = phi;
            for i = 2:N-1
                for j = 2:M-1
                    % Update phi using Poisson's equation by FDM 
                    phi(i, j) = (1/(2/h^2 + 2/k^2)) * ( (phi_old(i-1,j) + phi_old(i+1,j))/h^2 + (phi_old(i,j-1) + phi_old(i,j+1))/k^2 + (rho(i,j)/epsilon) );
                end
            end
        
            % Check difference for convergence
            if max(abs(phi(:)-phi_old(:))) < tolerance
                break;
            end
        iter = iter +1;    
        end
        
        % check iterations completed
        disp(iter);
        
        % Plot the electrosta potential distribution in contour plot
        figure(2)
        contourf(X, Y, phi, 100, 'LineColor', 'none');
        colorbar;
        set(gca, 'YDir', 'reverse');
        
        xlabel('x','FontSize',15);
        ylabel('y','FontSize',15);
        title('Electrostatic Potential Distribution','FontSize',15);
   

 % MAGNETOSTATIC POTENTIAL 

    elseif(choice==3)
    
        % Constants
        Permeability = 1; % Zero medium
        mu = Permeability*pi*4e-7; % gravitational constant
        
        % Initializing magnetostatic potential
        phi = zeros(M, N);
        
        % An arbitrary function for current density J as a function of x and y
        J_function = input('Enter current density (J): '); % function

        % Current density J at each grid point
        J = J_function(X, Y) .* ones(size(phi));
        
        
        % Input boundary conditions
        phi_top = input('Enter The Top Potential:'); % potential at the top boundary
        phi_bottom = input('Enter The Bottom Potential:'); % potential at the bottom boundary
        phi_left = input('Enter The Left Potential:'); % potential at the left boundary
        phi_right = input('Enter The Right Potential:'); % potential at the right boundary

        % Apply boundary conditions
        phi(1,:) = phi_top;
        phi(end,:) = phi_bottom;
        phi(:,1) = phi_left;
        phi(:,end) = phi_right;

        % Apply corner values of grid (Average)
        phi(1,1) = (phi_top + phi_left)/2; % Top-left corner
        phi(1,end) = (phi_top + phi_left)/2; % Top-right corner
        phi(end,1) = (phi_top + phi_left)/2; % Bottom-left corner
        phi(end,end) = (phi_top + phi_left)/2; % Bottom-right corner
        
        
        % Iteration for FDM
        iter = 0;
        tolerance = 1e-8; % tolerance for convergence
        while (1)
            phi_old = phi;
            for i = 2:N-1
                for j = 2:M-1
                    % Update phi using Poisson's equation by FDM 
                    phi(i, j) = (1/(2/h^2 + 2/k^2)) * ( (phi_old(i-1,j) + phi_old(i+1,j))/h^2 + (phi_old(i,j-1) + phi_old(i,j+1))/k^2 + (mu*J(i,j)));
                end
            end
        
            % Check difference for convergence
            if max(abs(phi(:)-phi_old(:))) < tolerance
                break;
            end
        iter = iter +1;    
        end
        
        % check iterations completed
        disp(iter);
        
        % Plot the gravitational potential distribution in contour plot
        figure(3)
        contourf(X, Y, phi, 100, 'LineColor', 'none');
        colorbar;
        set(gca, 'YDir', 'reverse');
        
        xlabel('x','FontSize',15);
        ylabel('y','FontSize',15);
        title('Magnetic Potential Distribution','FontSize',15);

    end


% EXIT

    if(choice==0)
        break;
    end
end
